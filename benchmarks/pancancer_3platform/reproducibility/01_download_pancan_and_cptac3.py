"""
01_download_pancan_and_cptac3.py
Downloads 100% open-access public pan-cancer validation datasets:
  1. TCGA PanCanAtlas (4 bulk files from NCI GDC + TCGA case->project map):
     - mc3.v0.2.8.PUBLIC.maf.gz (~753 MB)
     - broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.seg (~166 MB; PURE total-intensity CBS, ZERO BAF)
     - TCGA_mastercalls.abs_tables_JSedit.fixed.txt (~0.9 MB; purity, ploidy, WGD)
     - TCGA_mastercalls.abs_segtabs.fixed.txt (~253 MB; Modal_HSCN_1/2 allele-specific truth)
  2. NCI GDC CPTAC-3 Pan-Cancer (non-TCGA multi-organ WES/WGS):
     - Exact tumor-aliquot triples: Masked Somatic Mutation (MAF) + GATK4 CNV (.seg) + AscatNGS (allele-specific .seg)
     - Plus AscatNGS file-level metadata (purity, ploidy, primary_site, disease_type)
"""
import os
import sys
import json
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests

BASE_DIR = os.environ.get("SEG_VAF_LOH_WORK_DIR", "./study_work")
DATA_DIR = os.path.join(BASE_DIR, "data")
TCGA_DIR = os.path.join(DATA_DIR, "tcga_pancan")
CPTAC_DIR = os.path.join(DATA_DIR, "cptac3")
os.makedirs(TCGA_DIR, exist_ok=True)
os.makedirs(CPTAC_DIR, exist_ok=True)

PANCAN_FILES = {
    "mc3.v0.2.8.PUBLIC.maf.gz": "1c8cfe5f-e52d-41ba-94da-f15ea1337efc",
    "broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.seg": "00a32f7a-c85f-4f86-850d-be53973cbc4d",
    "TCGA_mastercalls.abs_tables_JSedit.fixed.txt": "4f277128-f793-4354-a13d-30cc7fe9f6b5",
    "TCGA_mastercalls.abs_segtabs.fixed.txt": "0f4f5701-7b61-41ae-bda9-2805d1ca9781",
}

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "seg-vaf-loh-pancancer-bench/0.3"})


def download_gdc_file(uuid: str, out_path: str, expected_min_bytes: int = 100) -> tuple[str, int, str]:
    if os.path.exists(out_path) and os.path.getsize(out_path) >= expected_min_bytes:
        return (out_path, os.path.getsize(out_path), "cached")
    url = f"https://api.gdc.cancer.gov/data/{uuid}"
    tmp_path = out_path + ".part"
    for attempt in range(4):
        try:
            with SESSION.get(url, stream=True, timeout=(15, 180)) as r:
                r.raise_for_status()
                total = 0
                with open(tmp_path, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            f.write(chunk)
                            total += len(chunk)
            if total >= expected_min_bytes:
                os.replace(tmp_path, out_path)
                return (out_path, total, "downloaded")
        except Exception as e:
            if attempt == 3:
                return (out_path, 0, f"ERROR: {e}")
            time.sleep(2 ** attempt)
    return (out_path, 0, "ERROR: retries_exhausted")


def fetch_tcga_case_projects():
    out_json = os.path.join(TCGA_DIR, "tcga_case_projects.json")
    if os.path.exists(out_json) and os.path.getsize(out_json) > 10000:
        print(f"[TCGA] Cached case->project map: {out_json}", flush=True)
        return
    print("[TCGA] Fetching case -> project_id map from GDC API...", flush=True)
    filters = {"op": "in", "content": {"field": "project.program.name", "value": ["TCGA"]}}
    params = {
        "filters": json.dumps(filters),
        "fields": "submitter_id,project.project_id,primary_site,disease_type",
        "size": "15000",
    }
    r = SESSION.get("https://api.gdc.cancer.gov/cases", params=params, timeout=60)
    r.raise_for_status()
    hits = r.json()["data"]["hits"]
    mapping = {}
    for h in hits:
        sid = h.get("submitter_id")
        if sid:
            mapping[sid] = {
                "project_id": h.get("project", {}).get("project_id", "UNKNOWN"),
                "primary_site": h.get("primary_site", ""),
                "disease_type": h.get("disease_type", ""),
            }
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(mapping, f)
    print(f"[TCGA] Saved {len(mapping)} case->project records.", flush=True)


def fetch_cptac3_manifest():
    manifest_path = os.path.join(CPTAC_DIR, "cptac3_aliquot_triples.json")
    if os.path.exists(manifest_path) and os.path.getsize(manifest_path) > 10000:
        with open(manifest_path, "r", encoding="utf-8") as f:
            triples = json.load(f)
        print(f"[CPTAC-3] Cached manifest: {len(triples)} exact tumor-aliquot triples.", flush=True)
        return triples

    print("[CPTAC-3] Querying GDC API for open MAF + GATK4 CNV + AscatNGS files...", flush=True)
    filters = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": ["CPTAC-3"]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}},
            {"op": "in", "content": {"field": "analysis.workflow_type", "value": [
                "Aliquot Ensemble Somatic Variant Merging and Masking",
                "GATK4 CNV",
                "AscatNGS",
            ]}},
            {"op": "in", "content": {"field": "data_type", "value": [
                "Masked Somatic Mutation",
                "Copy Number Segment",
                "Allele-specific Copy Number Segment",
            ]}},
        ],
    }
    fields = ",".join([
        "file_id",
        "file_name",
        "file_size",
        "data_type",
        "analysis.workflow_type",
        "cases.case_id",
        "cases.submitter_id",
        "cases.primary_site",
        "cases.disease_type",
        "cases.samples.sample_type",
        "cases.samples.portions.analytes.aliquots.aliquot_id",
        "cases.samples.portions.analytes.aliquots.submitter_id",
        "associated_entities.entity_id",
        "associated_entities.entity_submitter_id",
        "associated_entities.entity_type",
        "associated_entities.case_id",
        "analysis.metadata.read_groups.library_strategy",
    ])
    r = SESSION.get(
        "https://api.gdc.cancer.gov/files",
        params={"filters": json.dumps(filters), "fields": fields, "size": "10000"},
        timeout=90,
    )
    r.raise_for_status()
    hits = r.json()["data"]["hits"]
    print(f"[CPTAC-3] Retrieved {len(hits)} file records from GDC.", flush=True)

    # Index by exact tumor aliquot_id (excluding normal aliquots!)
    by_aliquot = {}
    for h in hits:
        wf = h.get("analysis", {}).get("workflow_type", "")
        dt = h.get("data_type", "")
        if wf == "Aliquot Ensemble Somatic Variant Merging and Masking" and dt == "Masked Somatic Mutation":
            role = "maf"
        elif wf == "GATK4 CNV" and dt == "Copy Number Segment":
            role = "seg"
        elif wf == "AscatNGS" and dt == "Allele-specific Copy Number Segment":
            role = "ascat"
        else:
            continue

        cases = h.get("cases", [])
        if not cases:
            continue
        c0 = cases[0]
        case_submitter = c0.get("submitter_id", "")
        primary_site = c0.get("primary_site", "")
        disease_type = c0.get("disease_type", "")

        # Identify exact tumor aliquot(s) from samples -> aliquots, intersected with associated_entities
        tumor_aliquots = {}
        for s in c0.get("samples", []):
            stype = (s.get("sample_type") or "").lower()
            if "normal" in stype or "blood" in stype:
                continue
            for p in s.get("portions", []):
                for a in p.get("analytes", []):
                    for alq in a.get("aliquots", []):
                        aid = alq.get("aliquot_id")
                        if aid:
                            tumor_aliquots[aid] = (alq.get("submitter_id", ""), s.get("sample_type", ""))

        assoc_ids = [
            ae.get("entity_id")
            for ae in h.get("associated_entities", [])
            if ae.get("entity_type") == "aliquot"
        ]
        matched = [aid for aid in assoc_ids if aid in tumor_aliquots]
        if len(matched) != 1:
            # Fallback: if only 1 tumor aliquot in sample metadata, use it only if matched uniquely
            if len(matched) == 0 and len(tumor_aliquots) == 1:
                matched = list(tumor_aliquots.keys())
            else:
                continue
        aid = matched[0]
        asub, stype = tumor_aliquots[aid]

        rec = by_aliquot.setdefault(aid, {
            "aliquot_id": aid,
            "aliquot_submitter_id": asub,
            "case_submitter_id": case_submitter,
            "primary_site": primary_site,
            "disease_type": disease_type,
            "sample_type": stype,
            "files": {},
        })
        # Deterministic pick if duplicate file for same role (smallest file_id)
        prev = rec["files"].get(role)
        cur = {"file_id": h["file_id"], "file_name": h["file_name"], "file_size": h.get("file_size", 0)}
        if prev is None or cur["file_id"] < prev["file_id"]:
            rec["files"][role] = cur

    # Keep only exact tumor-aliquot triples with all 3 modalities AND 1 aliquot per patient (primary tumor preferred)
    complete = [r for r in by_aliquot.values() if set(r["files"].keys()) == {"maf", "seg", "ascat"}]
    # Deduplicate to 1 tumor aliquot per case (prefer Primary Tumor, then deterministic aliquot_id)
    by_case = {}
    for r in complete:
        cid = r["case_submitter_id"]
        is_primary = 0 if "primary" in r["sample_type"].lower() else 1
        key = (is_primary, r["aliquot_id"])
        if cid not in by_case or key < by_case[cid][0]:
            by_case[cid] = (key, r)
    triples = [v[1] for _, v in sorted(by_case.items())]

    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(triples, f, indent=1)
    total_mb = sum(
        r["files"][k]["file_size"] for r in triples for k in ("maf", "seg", "ascat")
    ) / 1e6
    print(f"[CPTAC-3] Exact 1-per-case tumor-aliquot triples: {len(triples)} (total {total_mb:.1f} MB)", flush=True)
    return triples


def download_cptac3_files(triples):
    sub_dirs = {k: os.path.join(CPTAC_DIR, k) for k in ("maf", "seg", "ascat")}
    for d in sub_dirs.values():
        os.makedirs(d, exist_ok=True)

    tasks = []
    for r in triples:
        aid = r["aliquot_id"]
        for role in ("maf", "seg", "ascat"):
            fi = r["files"][role]
            ext = ".maf.gz" if role == "maf" else ".tsv"
            out_p = os.path.join(sub_dirs[role], f"{aid}_{fi['file_id']}{ext}")
            tasks.append((fi["file_id"], out_p))

    t0 = time.time()
    n_ok = n_cached = n_err = 0
    total_bytes = 0
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(download_gdc_file, uid, path, 50) for uid, path in tasks]
        for idx, fut in enumerate(as_completed(futs), 1):
            path, sz, st = fut.result()
            total_bytes += sz
            if st == "downloaded":
                n_ok += 1
            elif st == "cached":
                n_cached += 1
            else:
                n_err += 1
                if n_err <= 10:
                    print(f"  [WARN] {path}: {st}", flush=True)
            if idx % 500 == 0 or idx == len(tasks):
                print(
                    f"[CPTAC-3] Progress {idx}/{len(tasks)} | dl={n_ok} cached={n_cached} err={n_err} | "
                    f"{total_bytes/1e6:.1f} MB | {time.time()-t0:.1f}s",
                    flush=True,
                )


def main():
    t0 = time.time()
    print("=== STEP 1A: TCGA PanCanAtlas Bulk Download (4 files) ===", flush=True)
    fetch_tcga_case_projects()
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(download_gdc_file, uuid, os.path.join(TCGA_DIR, fname), 10000): fname
            for fname, uuid in PANCAN_FILES.items()
        }
        for fut in as_completed(futs):
            fname = futs[fut]
            path, sz, st = fut.result()
            print(f"  [TCGA] {fname}: {st} ({sz/1e6:.1f} MB)", flush=True)

    print("\n=== STEP 1B: NCI GDC CPTAC-3 Exact Tumor-Aliquot Triples ===", flush=True)
    triples = fetch_cptac3_manifest()
    download_cptac3_files(triples)
    print(f"\n=== ALL DOWNLOADS COMPLETE in {time.time()-t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
