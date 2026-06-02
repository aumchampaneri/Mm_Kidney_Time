from pathlib import Path
import pandas as pd
import scanpy as sc
from bioservices import KEGG

OUT = Path(__file__).parent.resolve()
OUT.mkdir(parents=True, exist_ok=True)

# BioMart: prefer local CSV; otherwise query Ensembl with HTTPS host and tolerate failure
biomart_csv = OUT / "biomart_mmusculus.csv"
if biomart_csv.exists():
    biomart_df = pd.read_csv(biomart_csv)
else:
    try:
        biomart_df = pd.DataFrame(
            sc.queries.biomart_annotations(
                "mmusculus", ["external_gene_name", "ensembl_gene_id"], host="https://www.ensembl.org/biomart"
            )
        )
        biomart_df.to_csv(biomart_csv, index=False)
    except Exception as e:
        print(f"BioMart query failed: {e}")
        biomart_df = pd.DataFrame(columns=["external_gene_name", "ensembl_gene_id"])

# KEGG pathways
kegg = KEGG(); kegg.organism = "mmu"
paths = {"complement_cascade": "mmu04610"}

rows = []
for name, kid in paths.items():
    try:
        parsed = kegg.parse(kegg.get(kid) or "") or {}
        rows += [{"pathway": name, "gene": desc.split(";")[0].strip()} for desc in parsed.get("GENE", {}).values()]
    except Exception:
        pass

rows_df = pd.DataFrame(rows)
if not rows_df.empty:
    rows_df.to_csv(OUT / "mouse_inflammatory_pathways_gene_mapping.csv", index=False)
    rows_df["gene"].dropna().drop_duplicates().sort_values().to_frame("gene").to_csv(
        OUT / "mouse_inflammatory_unique_genes.csv", index=False
    )
    for p, g in rows_df.groupby("pathway"):
        g[["gene"]].drop_duplicates().sort_values("gene").to_csv(OUT / f"mouse_{p}_genes.csv", index=False)

# Merge KEGG complement file with BioMart if present
kegg_file = OUT / "mouse_complement_cascade_genes.csv"
if kegg_file.exists():
    kegg_df = pd.read_csv(kegg_file)
    if not biomart_df.empty:
        pd.merge(kegg_df, biomart_df, left_on="gene", right_on="external_gene_name", how="inner").to_csv(
            OUT / "kegg_biomart_alignment.csv", index=False
        )
    else:
        print("BioMart data missing; skipping merge.")