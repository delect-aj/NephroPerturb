#!/usr/bin/env python
"""Assemble the NephroPerturb SQLite metadata database from build products."""
import argparse
import json
import sqlite3
import sys
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, load_settings, paths, release_data_tag, resolve_store


def add_indexes(con):
    stmts = [
        "CREATE UNIQUE INDEX IF NOT EXISTS idx_genes_entrez ON genes(entrez_id)",
        "CREATE UNIQUE INDEX IF NOT EXISTS idx_genes_symbol ON genes(symbol)",
        "CREATE INDEX IF NOT EXISTS idx_genes_colidx ON genes(matrix_col_idx)",
        "CREATE UNIQUE INDEX IF NOT EXISTS idx_cp_pert ON compounds(pert_id)",
        "CREATE INDEX IF NOT EXISTS idx_cp_inchikey ON compounds(inchikey)",
        "CREATE INDEX IF NOT EXISTS idx_cp_ik14 ON compounds(inchikey14)",
        "CREATE INDEX IF NOT EXISTS idx_cp_row ON compounds(matrix_row_idx)",
        "CREATE INDEX IF NOT EXISTS idx_cp_phase ON compounds(clinical_phase)",
        "CREATE UNIQUE INDEX IF NOT EXISTS idx_scaffold_ik14 ON scaffolds(inchikey14)",
        "CREATE UNIQUE INDEX IF NOT EXISTS idx_gen_pert ON perturbations_genetic(pert_id)",
        "CREATE INDEX IF NOT EXISTS idx_target_pert ON drug_targets(pert_id)",
        "CREATE INDEX IF NOT EXISTS idx_target_gene ON drug_targets(entrez_id)",
        "CREATE INDEX IF NOT EXISTS idx_nexpr_gene ON kidney_expression(entrez_id)",
        "CREATE INDEX IF NOT EXISTS idx_cases_disease ON renal_case_studies(disease_name)",
        "CREATE INDEX IF NOT EXISTS idx_hgenes_symbol ON human_genes(hgnc_symbol)",
        "CREATE INDEX IF NOT EXISTS idx_hgenes_ensembl ON human_genes(ensembl_id)",
        "CREATE INDEX IF NOT EXISTS idx_hgenes_l1000 ON human_genes(in_l1000)",
        "CREATE INDEX IF NOT EXISTS idx_tgen_score ON target_genetics_human(scorecard_score)",
        "CREATE INDEX IF NOT EXISTS idx_coloc_entrez ON target_trait_coloc(entrez_id)",
        "CREATE INDEX IF NOT EXISTS idx_coloc_h4 ON target_trait_coloc(coloc_h4)",
        "CREATE INDEX IF NOT EXISTS idx_net_ctx_a ON kidney_network_edges(context_tissue, entrez_a, posterior_prob DESC)",
        "CREATE INDEX IF NOT EXISTS idx_net_ctx_b ON kidney_network_edges(context_tissue, entrez_b, posterior_prob DESC)",
        "CREATE INDEX IF NOT EXISTS idx_scpath_entrez ON sc_pathology_expr(entrez_id)",
        "CREATE INDEX IF NOT EXISTS idx_clinref_ik14 ON clinical_reference_drugs(inchikey14)",
        "CREATE INDEX IF NOT EXISTS idx_tme_entrez ON target_mechanism_edges(entrez_id)",
        "CREATE INDEX IF NOT EXISTS idx_tme_symbol ON target_mechanism_edges(hgnc_symbol)",
        "CREATE INDEX IF NOT EXISTS idx_tme_ik ON target_mechanism_edges(inchikey)",
        "CREATE INDEX IF NOT EXISTS idx_tme_ik14 ON target_mechanism_edges(inchikey14)",
    ]
    for stmt in stmts:
        con.execute(stmt)


def build_cases(store):
    """Real GEO cohort & human single-cell cases with full provenance."""
    with open(ROOT / "config" / "renal_cases.yaml") as fh:
        cases = yaml.safe_load(fh)["cases"]
    rows = []
    for case_id, c in cases.items():
        rows.append({
            "case_id": case_id,
            "disease_name": c["disease_name"],
            "disease_code": c.get("disease_code"),
            "case_tier": c.get("case_tier", "bulk_biopsy_bm2"),
            "cell_type": c.get("cell_type"),
            "compartment": c["compartment"],
            "dataset_accession": c.get("dataset_accession") or c.get("gse"),
            "pmid": c.get("pmid"),
            "gse": c.get("gse"),
            "study_id": c.get("study_id"),
            "platform": c.get("platform"),
            "n_disease": c.get("n_disease"),
            "n_control": c.get("n_control"),
            "n_donors_case": c.get("n_donors_case") or c.get("n_disease"),
            "n_donors_ctrl": c.get("n_donors_ctrl") or c.get("n_control"),
            "matrix_sha256": c.get("matrix_sha256"),
            "top_n": c.get("top_n"),
            "up_genes_json": json.dumps(c["up"]),
            "down_genes_json": json.dumps(c["down"]),
        })
    return pd.DataFrame(rows)


def _create_pure_human_tables(con):
    """Ensure all 6 v2.0 pure-human multi-omics DDL tables exist with keys & constraints."""
    ddl_stmts = [
        """CREATE TABLE IF NOT EXISTS human_genes (
            entrez_id TEXT PRIMARY KEY,
            hgnc_id TEXT,
            hgnc_symbol TEXT NOT NULL,
            ensembl_id TEXT,
            aliases TEXT,
            prev_symbols TEXT,
            in_l1000 INTEGER NOT NULL DEFAULT 0,
            l1000_col_idx INTEGER
        )""",
        """CREATE TABLE IF NOT EXISTS target_genetics_human (
            entrez_id TEXT PRIMARY KEY REFERENCES human_genes(entrez_id),
            scorecard_tier TEXT,
            scorecard_score REAL,
            is_convergent_causal INTEGER,
            n_human_evidence_layers INTEGER,
            has_human_kidney_pqtl INTEGER,
            kidney_pqtl_beta REAL,
            kidney_pqtl_p REAL,
            tub_eqtl_beta REAL,
            glom_eqtl_beta REAL,
            has_cf_eqtl INTEGER,
            has_meqtl_support INTEGER,
            max_renal_coloc_h4 REAL,
            max_ot_l2g_score REAL,
            consensus_risk_dir INTEGER,
            gnomad_loeuf REAL,
            gnomad_pli REAL,
            has_mendelian_renal_disease INTEGER,
            mendelian_renal_phenotypes_json TEXT
        )""",
        """CREATE TABLE IF NOT EXISTS target_trait_coloc (
            entrez_id TEXT NOT NULL REFERENCES human_genes(entrez_id),
            trait_id TEXT NOT NULL,
            trait_label TEXT NOT NULL,
            evidence_source TEXT NOT NULL,
            source_study TEXT NOT NULL,
            qtl_tissue TEXT NOT NULL,
            is_renal_native_qtl INTEGER NOT NULL,
            ot_l2g_score REAL,
            coloc_h4 REAL,
            coloc_h3 REAL,
            risk_dir_with_upreg INTEGER,
            PRIMARY KEY (entrez_id, trait_id, evidence_source, source_study)
        )""",
        """CREATE TABLE IF NOT EXISTS kidney_network_edges (
            context_tissue TEXT NOT NULL,
            entrez_a TEXT NOT NULL REFERENCES human_genes(entrez_id),
            entrez_b TEXT NOT NULL REFERENCES human_genes(entrez_id),
            posterior_prob REAL NOT NULL,
            module_id INTEGER,
            PRIMARY KEY (context_tissue, entrez_a, entrez_b)
        )""",
        """CREATE TABLE IF NOT EXISTS sc_pathology_expr (
            comparison_id TEXT NOT NULL,
            entrez_id TEXT NOT NULL REFERENCES human_genes(entrez_id),
            disease_code TEXT NOT NULL,
            cell_type TEXT NOT NULL,
            n_donors_case INTEGER NOT NULL,
            n_donors_ctrl INTEGER NOT NULL,
            log2fc REAL NOT NULL,
            fdr REAL NOT NULL,
            pct_case REAL,
            pct_ctrl REAL,
            dataset_accession TEXT NOT NULL,
            PRIMARY KEY (comparison_id, entrez_id)
        )""",
        """CREATE TABLE IF NOT EXISTS clinical_reference_drugs (
            chembl_id TEXT PRIMARY KEY,
            drug_name TEXT NOT NULL,
            inchikey TEXT,
            inchikey14 TEXT,
            canonical_smiles TEXT,
            max_clinical_phase INTEGER,
            is_approved INTEGER,
            action_type TEXT,
            targets_entrez_json TEXT,
            renal_indications_json TEXT,
            tdiki_struct_prob REAL,
            has_perturbation_profile INTEGER NOT NULL DEFAULT 0,
            matched_pert_ids_json TEXT
        )""",
    ]
    for table in (
        "human_genes", "target_genetics_human", "target_trait_coloc",
        "kidney_network_edges", "sc_pathology_expr", "clinical_reference_drugs",
    ):
        con.execute(f"DROP TABLE IF EXISTS {table}")
    for stmt in ddl_stmts:
        con.execute(stmt)


def _insert_parquet_if_exists(con, parquet_path: Path, table: str, cols: list[str], chunksize: int = 5000):
    if not parquet_path.exists():
        return 0
    df = pd.read_parquet(parquet_path)
    if df.empty:
        return 0
    for c in cols:
        if c not in df.columns:
            df[c] = None
    df = df[cols]
    df.to_sql(table, con, if_exists="append", index=False, method="multi", chunksize=chunksize)
    return len(df)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", default="phase1_2", help="phase1_2 | lincs2020")
    args = ap.parse_args()

    cfg = load_settings()
    base_store = paths()["store"]
    ann = base_store / "annotations"
    store = resolve_store(args.release, cfg)
    db = store / "nephroperturb.db"
    con = sqlite3.connect(db)
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("PRAGMA synchronous=NORMAL")

    uni_path = store / "genes" / "gene_universe.parquet"
    if not uni_path.exists():
        uni_path = base_store / "genes" / "gene_universe.parquet"
    genes = pd.read_parquet(uni_path)
    hgnc_path = ann / "hgnc.parquet"
    if hgnc_path.exists():
        hgnc = pd.read_parquet(hgnc_path)[
            ["entrez_id", "hgnc_id", "hgnc_symbol", "ensembl_id", "aliases"]]
        genes = genes.merge(hgnc, on="entrez_id", how="left")
    genes.to_sql("genes", con, if_exists="replace", index=False,
                 method="multi", chunksize=5000)

    compounds = pd.read_parquet(store / "chem" / "compounds.parquet")
    compounds["data_release"] = release_data_tag(args.release)
    compounds["pert_iname_lower"] = compounds["pert_iname"].fillna("").str.lower().str.strip()
    diril_full = None
    diril_path = ann / "diril.parquet"
    if diril_path.exists():
        diril_full = pd.read_parquet(diril_path)
        db_cols = [c for c in ("inchikey14", "drugbank_id", "atc_code") if c in diril_full.columns]
        compounds = compounds.merge(
            diril_full[db_cols].dropna(subset=["inchikey14"]).drop_duplicates("inchikey14"),
            on="inchikey14", how="left", suffixes=("", "_diril"))
    hub_path = ann / "repurposing_hub.parquet"
    if hub_path.exists():
        hub = pd.read_parquet(hub_path)
        cols = [c for c in ("pert_iname_lower", "clinical_phase", "moa", "target",
                            "disease_area", "indication") if c in hub.columns]
        compounds = compounds.merge(hub[cols].drop_duplicates("pert_iname_lower"),
                                    on="pert_iname_lower", how="left")
    diril_path = ann / "nephrotoxicity_diril.parquet"
    if diril_path.exists():
        compounds = compounds.merge(
            pd.read_parquet(diril_path)[["pert_id", "diril_label", "match_method"]],
            on="pert_id", how="left")
    tdiki_path = store / "matrices" / "tdiki_cp.parquet"
    if tdiki_path.exists():
        tdiki_cols = ["pert_id", "tdiki_prob", "tdiki_tier"]
        tdiki_frame = pd.read_parquet(tdiki_path)
        tdiki_cols += [
            c for c in (
                "tdiki_struct", "tdiki_tx", "tdiki_3d",
                "tdiki_transporter", "tdiki_uncert", "tdiki_ad_sim", "tdiki_in_domain",
            )
            if c in tdiki_frame.columns
        ]
        compounds = compounds.merge(tdiki_frame[tdiki_cols], on="pert_id", how="left")
    compounds.to_sql("compounds", con, if_exists="replace", index=False,
                     method="multi", chunksize=2000)

    if "tdiki_prob" in compounds.columns:
        compounds["diril_source"] = compounds["diril_label"].map(
            lambda v: "FDA_DIRIL_2024" if pd.notna(v) else None)
        nephro = compounds[["pert_id", "diril_label", "diril_source",
                            "tdiki_prob", "tdiki_tier"]] \
            if "match_method" not in compounds.columns else \
            compounds[["pert_id", "diril_label", "diril_source", "tdiki_prob",
                       "tdiki_tier", "match_method"]]
        nephro = nephro.rename(columns={"match_method": "diril_match"})
        nephro.to_sql("nephrotoxicity", con, if_exists="replace", index=False,
                      method="multi", chunksize=2000)

    scaffolds = pd.read_parquet(store / "chem" / "scaffolds.parquet")
    phase_rank = {"launched": 5, "approved": 5, "phase 4": 4, "phase 3": 3,
                  "phase 2": 2, "phase 1": 1, "preclinical": 0}
    rank_label = {v: k for k, v in phase_rank.items()}
    if "clinical_phase" in compounds.columns:
        tmp = compounds.dropna(subset=["inchikey14"]).copy()
        tmp["phase_rank"] = tmp["clinical_phase"].fillna("").str.lower().map(phase_rank)
        best = tmp.groupby("inchikey14")["phase_rank"].max()
        scaffolds["highest_phase"] = scaffolds["inchikey14"].map(best).map(rank_label)
    if "diril_label" in compounds.columns:
        tmp = compounds.dropna(subset=["inchikey14"])
        def consensus(values):
            if (values == 1).any():
                return "positive"
            if (values == 0).any():
                return "negative"
            return None
        scaffolds["diril_consensus"] = scaffolds["inchikey14"].map(
            tmp.groupby("inchikey14")["diril_label"].agg(consensus))
    scaffolds.to_sql("scaffolds", con, if_exists="replace", index=False,
                     method="multi", chunksize=5000)

    genetic = pd.read_parquet(store / "genetic_index.parquet")
    genetic["target_symbol"] = genetic["pert_iname"].fillna("").str.upper()
    entrez_map = dict(zip(genes["symbol"].str.upper(), genes["entrez_id"]))
    genetic["target_entrez_id"] = genetic["target_symbol"].map(entrez_map)
    crispr_path = paths()["data"] / "LINCS_L1000_CRISPR_KO_Consensus_Sigs.gmt"
    if crispr_path.exists():
        crispr_genes = set()
        with open(crispr_path) as fh:
            for line in fh:
                name = line.split("\t", 1)[0].upper()
                crispr_genes.add(name.rsplit("_", 1)[0])
        genetic["has_crispr_consensus"] = genetic["target_symbol"].isin(crispr_genes)
    genetic.to_sql("perturbations_genetic", con, if_exists="replace", index=False,
                   method="multi", chunksize=5000)

    targets_merged_path = ann / "drug_targets_merged.parquet"
    targets_path = ann / "drug_targets_hub.parquet"
    if targets_merged_path.exists():
        mt = pd.read_parquet(targets_merged_path)
        valid_pids = set(compounds["pert_id"])
        name2pert = compounds[["pert_iname_lower", "pert_id"]].drop_duplicates("pert_iname_lower")
        has_pid = mt[mt["pert_id"].isin(valid_pids)].copy()
        has_pid["moa"] = has_pid.get("action_type")
        frames_dt = [has_pid[["pert_id", "target_symbol", "entrez_id", "moa"]]]
        if "inchikey14" in mt.columns and "inchikey14" in compounds.columns:
            ik_df = compounds[["inchikey14", "pert_id"]].dropna(subset=["inchikey14"]).drop_duplicates()
            m_ik = mt.dropna(subset=["inchikey14"]).drop(columns=["pert_id"], errors="ignore").merge(
                ik_df, on="inchikey14", how="inner"
            )
            m_ik["moa"] = m_ik.get("action_type")
            frames_dt.append(m_ik[["pert_id", "target_symbol", "entrez_id", "moa"]])
        m_nm = mt.dropna(subset=["pert_iname_lower"]).drop(columns=["pert_id"], errors="ignore").merge(
            name2pert, on="pert_iname_lower", how="inner"
        )
        m_nm["moa"] = m_nm.get("action_type")
        frames_dt.append(m_nm[["pert_id", "target_symbol", "entrez_id", "moa"]])
        targets = pd.concat(frames_dt, ignore_index=True).drop_duplicates(["pert_id", "entrez_id"])
        targets.to_sql("drug_targets", con, if_exists="replace", index=False, method="multi", chunksize=5000)
    elif targets_path.exists():
        targets = pd.read_parquet(targets_path)
        name2pert = (compounds[["pert_iname_lower", "pert_id"]]
                     .drop_duplicates("pert_iname_lower"))
        targets = targets.merge(name2pert, on="pert_iname_lower", how="inner")
        targets = targets[["pert_id", "target_symbol", "entrez_id", "moa"]].drop_duplicates()
        targets.to_sql("drug_targets", con, if_exists="replace", index=False,
                       method="multi", chunksize=5000)

    evidence_path = ann / "clinical_diki_evidence.parquet"
    if evidence_path.exists():
        pd.read_parquet(evidence_path).to_sql(
            "clinical_diki_evidence", con, if_exists="replace", index=False,
            method="multi", chunksize=5000)

    expr_path = ann / "kidney_expression.parquet"
    if expr_path.exists():
        expr = pd.read_parquet(expr_path)
        expr.to_sql("kidney_expression", con, if_exists="replace", index=False,
                    method="multi", chunksize=5000)

    cases = build_cases(store)
    cases.to_sql("renal_case_studies", con, if_exists="replace", index=False)

    con.execute("""CREATE TABLE IF NOT EXISTS job_provenance (
        job_id TEXT PRIMARY KEY, created_at TEXT, query_modality TEXT, sop_id TEXT,
        params_json TEXT, input_hash TEXT, result_summary_json TEXT, llm_used INTEGER)""")

    _create_pure_human_tables(con)
    _insert_parquet_if_exists(con, ann / "human_genes.parquet", "human_genes", [
        "entrez_id", "hgnc_id", "hgnc_symbol", "ensembl_id",
        "aliases", "prev_symbols", "in_l1000", "l1000_col_idx",
    ])
    _insert_parquet_if_exists(con, ann / "target_genetics_human.parquet", "target_genetics_human", [
        "entrez_id", "scorecard_tier", "scorecard_score", "is_convergent_causal",
        "n_human_evidence_layers", "has_human_kidney_pqtl", "kidney_pqtl_beta", "kidney_pqtl_p",
        "tub_eqtl_beta", "glom_eqtl_beta", "has_cf_eqtl", "has_meqtl_support",
        "max_renal_coloc_h4", "max_ot_l2g_score", "consensus_risk_dir",
        "gnomad_loeuf", "gnomad_pli", "has_mendelian_renal_disease", "mendelian_renal_phenotypes_json",
    ])
    _insert_parquet_if_exists(con, ann / "target_trait_coloc.parquet", "target_trait_coloc", [
        "entrez_id", "trait_id", "trait_label", "evidence_source", "source_study",
        "qtl_tissue", "is_renal_native_qtl", "ot_l2g_score", "coloc_h4", "coloc_h3", "risk_dir_with_upreg",
    ], chunksize=2000)
    _insert_parquet_if_exists(con, ann / "kidney_network_edges.parquet", "kidney_network_edges", [
        "context_tissue", "entrez_a", "entrez_b", "posterior_prob", "module_id",
    ], chunksize=10000)
    _insert_parquet_if_exists(con, ann / "sc_pathology_expr.parquet", "sc_pathology_expr", [
        "comparison_id", "entrez_id", "disease_code", "cell_type",
        "n_donors_case", "n_donors_ctrl", "log2fc", "fdr", "pct_case", "pct_ctrl", "dataset_accession",
    ])
    _insert_parquet_if_exists(con, ann / "clinical_reference_drugs.parquet", "clinical_reference_drugs", [
        "chembl_id", "drug_name", "inchikey", "inchikey14", "canonical_smiles",
        "max_clinical_phase", "is_approved", "action_type", "targets_entrez_json",
        "renal_indications_json", "tdiki_struct_prob", "has_perturbation_profile", "matched_pert_ids_json",
    ], chunksize=2000)
    _insert_parquet_if_exists(con, ann / "target_mechanism_edges.parquet", "target_mechanism_edges", [
        "chembl_id", "compound_name", "inchikey", "inchikey14", "canonical_smiles", "stereo_specified",
        "drug_type", "max_clinical_stage", "entrez_id", "hgnc_symbol", "ensembl_id", "species",
        "target_type", "action_type", "direction_class", "mechanism_of_action", "assay_type",
        "endpoint_type", "relation", "value", "units", "is_drug_level_moa", "source", "source_ref",
    ], chunksize=2000)

    add_indexes(con)
    con.commit()
    counts = {}
    for table in ("genes", "compounds", "scaffolds", "perturbations_genetic",
                  "drug_targets", "kidney_expression", "renal_case_studies",
                  "human_genes", "target_genetics_human", "target_trait_coloc",
                  "kidney_network_edges", "sc_pathology_expr", "clinical_reference_drugs"):
        counts[table] = con.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
    con.close()
    print(f"[db] {db} -> {counts}")


if __name__ == "__main__":
    main()
