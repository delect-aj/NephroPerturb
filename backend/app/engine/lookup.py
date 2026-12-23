"""Shared lightweight lookup helpers for target mimicry and ECFP4 Tanimoto search.

Used by both REST API (main.py) and MCP Server (mcp_server.py) to avoid
code duplication and eliminate 1.5 GB genetic_consensus / float32 fingerprint
reads in Lite mode.
"""
import numpy as np
import pandas as pd

from ..core.store import get_store

_POPCNT_LUT = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint16)


def clean_val(value):
    if value is None:
        return None
    try:
        if value != value:  # NaN
            return None
    except Exception:
        pass
    if isinstance(value, (np.floating, float)):
        return float(value)
    if isinstance(value, (np.integer, int)):
        return int(value)
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    return value


def clean_record_dict(row) -> dict:
    """Convert a pandas Series/dict safely into JSON-serializable Python scalars."""
    items = row.items() if hasattr(row, "items") else dict(row).items()
    return {k: clean_val(v) for k, v in items}


def target_mimicry_top(symbol: str, top_k: int = 50):
    store = get_store()
    sym_upper = symbol.strip().upper()

    if store.is_lite:
        con = store.db()
        try:
            rows = con.execute(
                "SELECT pert_id, pert_iname, similarity FROM target_mimicry "
                "WHERE gene_symbol = ? ORDER BY rank ASC LIMIT ?",
                (sym_upper, int(top_k)),
            ).fetchall()
        finally:
            con.close()
        return [{"pert_id": r[0], "pert_iname": r[1], "similarity": float(r[2])}
                for r in rows]

    genetic = store.genetic_index_map()
    ko = genetic[genetic["pert_iname"].fillna("").str.upper() == sym_upper]
    if ko.empty:
        return []
    gen_mat = np.load(store.store / "matrices" / "genetic_consensus.npy", mmap_mode="r")
    pan = store.matrix("pan")
    ko_rows = ko["matrix_row_idx"].astype(int).tolist()[:3]
    ko_vec = np.mean([np.asarray(gen_mat[r]) for r in ko_rows], axis=0)
    ko_norm = np.linalg.norm(ko_vec) + 1e-9
    sims = []
    for start in range(0, pan.shape[0], 4000):
        block = np.asarray(pan[start:start + 4000])
        num = block @ ko_vec
        den = np.linalg.norm(block, axis=1) * ko_norm + 1e-9
        sims.append(num / den)
    sims = np.concatenate(sims)
    idx = np.argsort(-sims)[:top_k]
    return [{"pert_id": store.cp_index["pert_id"].iloc[i],
             "pert_iname": store.cp_index["pert_iname"].iloc[i],
             "similarity": float(sims[i])} for i in idx]


def _clean_float(value):
    v = clean_val(value)
    return None if v is None else float(v)


def _clean_int(value):
    v = clean_val(value)
    return None if v is None else int(v)


def _neighbor_record(pid, row, tani_score: float) -> dict:
    return {
        "pert_id": pid,
        "pert_iname": clean_val(row.get("pert_iname")),
        "tanimoto": float(tani_score),
        "moa": clean_val(row.get("moa")),
        "clinical_phase": clean_val(row.get("clinical_phase")),
        "tdiki_tier": clean_val(row.get("tdiki_tier")),
        "tdiki_prob": _clean_float(row.get("tdiki_prob")),
        "diril_label": _clean_int(row.get("diril_label")),
    }


def structure_similarity_search(smiles: str = None, pert_id: str = None, top_k: int = 20):
    store = get_store()

    if store.is_lite:
        packed, popcnt = store.ecfp4_packed()
        if pert_id:
            comp = store.find_compound(pert_id)
            if comp is None:
                raise LookupError("compound not found")
            pos = store.fp_position[comp["pert_id"]]
            q_packed = packed[pos]
            q_bits = int(popcnt[pos])
        elif smiles:
            try:
                from rdkit import Chem
                from rdkit.Chem import rdFingerprintGenerator
            except ImportError as exc:
                raise NotImplementedError(
                    "RDKit is not installed in this lite environment; query by pert_id instead"
                ) from exc
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError("invalid SMILES")
            gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
            bits = (np.frombuffer(gen.GetFingerprint(mol).ToBitString().encode(),
                                  dtype=np.uint8) - ord("0"))
            q_packed = np.packbits(bits)
            q_bits = int(bits.sum())
        else:
            raise ValueError("provide smiles or pert_id")

        inter = _POPCNT_LUT[np.bitwise_and(packed, q_packed[None, :])].sum(axis=1, dtype=np.float32)
        union = popcnt.astype(np.float32) + float(q_bits) - inter
        tani = inter / np.maximum(union, 1.0)
        k = min(int(top_k), len(tani))
        cand = np.argpartition(-tani, k - 1)[:k]
        cand = cand[np.argsort(-tani[cand])]
        pert_ids = store.compounds["pert_id"].to_numpy()
        results = []
        for idx in cand:
            pid = pert_ids[idx]
            row = store.compounds.loc[pid]
            if hasattr(row, "ndim") and row.ndim > 1:
                row = row.iloc[0]
            results.append(_neighbor_record(pid, row, tani[idx]))
        return results

    # Full mode fallback
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator

    if pert_id:
        comp = store.find_compound(pert_id)
        if comp is None:
            raise LookupError("compound not found")
        fps = np.load(store.store / "chem" / "ecfp4_cp.npy", mmap_mode="r")
        query = np.asarray(fps[store.fp_position[comp["pert_id"]]], dtype=np.float32)
    elif smiles:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError("invalid SMILES")
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        query = np.frombuffer(gen.GetFingerprint(mol).ToBitString().encode(),
                              dtype=np.uint8) - ord("0")
        query = query.astype(np.float32)
    else:
        raise ValueError("provide smiles or pert_id")

    fps = np.load(store.store / "chem" / "ecfp4_cp.npy", mmap_mode="r")
    qsum = query.sum()
    hits = []
    for start in range(0, fps.shape[0], 4000):
        block = np.asarray(fps[start:start + 4000], dtype=np.float32)
        inter = block @ query
        union = block.sum(axis=1) + qsum - inter
        tani = inter / np.maximum(union, 1)
        idx = np.argsort(-tani)[:top_k]
        for i in idx:
            hits.append((float(tani[i]), start + int(i)))
    hits = sorted(hits, reverse=True)[:top_k]
    pert_ids = store.compounds["pert_id"].to_numpy()
    results = []
    for score, idx in hits:
        pid = pert_ids[idx]
        row = store.compounds.loc[pid]
        if hasattr(row, "ndim") and row.ndim > 1:
            row = row.iloc[0]
        results.append(_neighbor_record(pid, row, score))
    return results


def _sqlite_table_exists(con, table_name: str) -> bool:
    row = con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
        (table_name,),
    ).fetchone()
    return row is not None


def _attach_compound_risk_info(con, drug_rows: list[dict], store) -> list[dict]:
    gc_df = store.genetic_causal_cp
    cp = store.compounds[~store.compounds.index.duplicated(keep="first")]
    enriched = []
    for d in drug_rows:
        pid = d.get("pert_id")
        row = dict(d)
        if pid and pid in cp.index:
            crow = cp.loc[pid]
            row["pert_iname"] = clean_val(crow.get("pert_iname"))
            row["clinical_phase"] = clean_val(crow.get("clinical_phase"))
            row["tdiki_tier"] = clean_val(crow.get("tdiki_tier"))
            row["tdiki_prob"] = _clean_float(crow.get("tdiki_prob"))
        if pid and pid in gc_df.index:
            gc = gc_df.loc[pid]
            row["dir_concordance"] = _clean_int(gc.get("dir_concordance"))
            row["genetic_conflict_flag"] = _clean_int(gc.get("genetic_conflict_flag"))
        enriched.append(row)
    return enriched


def get_target_genetics(symbol: str, top_k_coloc: int = 50, top_k_mimic: int = 25) -> dict:
    """Deterministic pure-human target genetic causality, HPA/GTEx expression & drug profile."""
    import json
    store = get_store()
    hgene = store.resolve_human_gene(symbol)
    if hgene is None:
        raise LookupError(f"human gene not found: {symbol}")
    eid = str(hgene["entrez_id"])
    hgnc_sym = str(hgene["hgnc_symbol"])

    expression = {}
    expr_df = store.kidney_expression
    if eid in expr_df.index:
        expression = clean_record_dict(expr_df.loc[eid])

    genetics_summary = {}
    trait_colocs = []
    drugs_l1000 = []
    clinical_ref_drugs = []
    ko_rows = []

    con = store.db()
    try:
        if _sqlite_table_exists(con, "target_genetics_human"):
            df_g = pd.read_sql("SELECT * FROM target_genetics_human WHERE entrez_id = ?", con, params=(eid,))
            if not df_g.empty:
                genetics_summary = clean_record_dict(df_g.iloc[0])
                raw_mend = genetics_summary.get("mendelian_renal_phenotypes_json")
                if isinstance(raw_mend, str) and raw_mend:
                    try:
                        genetics_summary["mendelian_renal_phenotypes"] = json.loads(raw_mend)
                    except Exception:
                        genetics_summary["mendelian_renal_phenotypes"] = []
                else:
                    genetics_summary["mendelian_renal_phenotypes"] = []
                loeuf = genetics_summary.get("gnomad_loeuf")
                genetics_summary["gnomad_loeuf_caution"] = bool(loeuf is not None and float(loeuf) < 0.35)

        if _sqlite_table_exists(con, "target_trait_coloc"):
            df_c = pd.read_sql(
                "SELECT trait_id, trait_label, evidence_source, source_study, qtl_tissue, "
                "is_renal_native_qtl, ot_l2g_score, coloc_h4, coloc_h3, risk_dir_with_upreg "
                "FROM target_trait_coloc WHERE entrez_id = ? "
                "ORDER BY is_renal_native_qtl DESC, COALESCE(coloc_h4, 0) DESC, COALESCE(ot_l2g_score, 0) DESC "
                "LIMIT ?",
                con, params=(eid, int(top_k_coloc)),
            )
            trait_colocs = [clean_record_dict(r) for r in df_c.to_dict("records")]

        df_dt = pd.read_sql(
            "SELECT DISTINCT pert_id, target_symbol, moa FROM drug_targets "
            "WHERE entrez_id = ? OR UPPER(target_symbol) = ?",
            con, params=(eid, hgnc_sym.upper()),
        )
        drugs_l1000 = _attach_compound_risk_info(con, df_dt.to_dict("records"), store)

        if _sqlite_table_exists(con, "clinical_reference_drugs"):
            # Indexed or selective JSON match on targets_entrez_json
            df_cr = pd.read_sql(
                "SELECT chembl_id, drug_name, max_clinical_phase, is_approved, action_type, "
                "targets_entrez_json, renal_indications_json, tdiki_struct_prob, has_perturbation_profile, matched_pert_ids_json "
                "FROM clinical_reference_drugs WHERE targets_entrez_json LIKE ?",
                con, params=(f'%"{eid}"%',),
            )
            for r in df_cr.to_dict("records"):
                rec = clean_record_dict(r)
                for jcol, out_k in (("targets_entrez_json", "targets_entrez"),
                                    ("renal_indications_json", "renal_indications"),
                                    ("matched_pert_ids_json", "matched_pert_ids")):
                    v = rec.get(jcol)
                    if isinstance(v, str) and v:
                        try:
                            rec[out_k] = json.loads(v)
                        except Exception:
                            rec[out_k] = []
                clinical_ref_drugs.append(rec)

        if store.is_lite:
            ko_rows = pd.read_sql(
                "SELECT pert_id, pert_type, n_sigs FROM perturbations_genetic "
                "WHERE target_entrez_id = ? OR UPPER(pert_iname) = ?",
                con, params=(eid, hgnc_sym.upper()),
            ).to_dict("records")
        else:
            genetic = store.genetic_index_map()
            ko = genetic[genetic["pert_iname"].fillna("").str.upper() == hgnc_sym.upper()]
            ko_rows = ko[["pert_id", "pert_type", "n_sigs"]].to_dict("records")
    finally:
        con.close()

    mimicking = []
    if int(hgene.get("in_l1000") or 0) == 1 or len(ko_rows) > 0:
        mimicking = target_mimicry_top(hgnc_sym, top_k=top_k_mimic)

    ts_cls = expression.get("tissue_specificity_class")
    return {
        "gene": clean_record_dict(hgene),
        "kidney_expression": expression,
        "tissue_specificity_class": ts_cls,
        "renal_presence_warning": (ts_cls == "low_renal_presence"),
        "genetics": genetics_summary,
        "trait_colocalisations": trait_colocs,
        "targeting_drugs": drugs_l1000,
        "clinical_reference_drugs": clinical_ref_drugs,
        "genetic_perturbations": [clean_record_dict(r) for r in ko_rows],
        "mimicking_compounds": mimicking,
        "provenance": {
            "species": "Homo sapiens",
            "ncbi_taxon_id": 9606,
            "sources": ["HGNC", "GTEx_v10", "HPA_v26", "Susztak_Biobank", "Open_Targets"],
        },
    }


VALID_NETWORK_CONTEXTS = {"kidney", "renal_glomerulus", "renal_tubule", "podocyte", "all"}
NETWORK_TISSUE_ORDER = ("kidney", "renal_glomerulus", "renal_tubule", "podocyte")


def expand_kidney_network(
    genes: list[str],
    context: str = "kidney",
    min_prob: float = 0.65,
    top_k: int = 25,
) -> dict:
    """1-hop expansion in HumanBase pure-human kidney functional networks."""
    ctx = str(context or "kidney").strip().lower()
    if ctx not in VALID_NETWORK_CONTEXTS:
        raise ValueError(f"invalid network context {context!r}; expected one of {sorted(VALID_NETWORK_CONTEXTS)}")
    contexts = list(NETWORK_TISSUE_ORDER) if ctx == "all" else [ctx]
    ctx_ph = ",".join("?" for _ in contexts)
    min_p = float(min_prob)
    k = max(1, min(int(top_k), 200))

    store = get_store()
    seeds = []
    missing = []
    seen_eids = set()
    for g in genes or []:
        hg = store.resolve_human_gene(g)
        if hg is None:
            missing.append(str(g))
            continue
        eid = str(hg["entrez_id"])
        if eid not in seen_eids:
            seen_eids.add(eid)
            seeds.append(clean_record_dict(hg))

    if not seeds:
        return {
            "context": ctx,
            "min_prob": min_p,
            "seeds": [],
            "missing_genes": missing,
            "neighbors": [],
            "edges": [],
            "edge_semantics": "undirected_human_functional_association",
        }

    seed_eids = [s["entrez_id"] for s in seeds]
    placeholders = ",".join("?" for _ in seed_eids)
    con = store.db()
    try:
        if not _sqlite_table_exists(con, "kidney_network_edges"):
            raise RuntimeError("kidney_network_edges table not built yet")
        sql = f"""
            SELECT context_tissue, entrez_a AS seed_eid, entrez_b AS nbr_eid, posterior_prob, module_id
            FROM kidney_network_edges
            WHERE context_tissue IN ({ctx_ph}) AND entrez_a IN ({placeholders}) AND posterior_prob >= ?
            UNION ALL
            SELECT context_tissue, entrez_b AS seed_eid, entrez_a AS nbr_eid, posterior_prob, module_id
            FROM kidney_network_edges
            WHERE context_tissue IN ({ctx_ph}) AND entrez_b IN ({placeholders}) AND posterior_prob >= ?
        """
        params = [*contexts, *seed_eids, min_p, *contexts, *seed_eids, min_p]
        edge_df = pd.read_sql(sql, con, params=params)

        if edge_df.empty:
            return {
                "context": ctx,
                "min_prob": min_p,
                "seeds": seeds,
                "missing_genes": missing,
                "neighbors": [],
                "edges": [],
                "edge_semantics": "undirected_human_functional_association",
            }

        edge_df["seed_eid"] = edge_df["seed_eid"].astype(str)
        edge_df["nbr_eid"] = edge_df["nbr_eid"].astype(str)
        seed_set = set(seed_eids)

        # Aggregate neighbor nodes (exclude self-loops back to seed set only when summarizing 1-hop neighbors)
        nbr_agg = {}
        for se, ne, prob, mod_id in zip(edge_df["seed_eid"], edge_df["nbr_eid"], edge_df["posterior_prob"], edge_df["module_id"]):
            if ne in seed_set:
                continue
            acc = nbr_agg.setdefault(ne, {"max_prob": 0.0, "sum_prob": 0.0, "seed_links": set(), "module_id": mod_id})
            p = float(prob)
            if p > acc["max_prob"]:
                acc["max_prob"] = p
            acc["sum_prob"] += p
            acc["seed_links"].add(se)
            if acc["module_id"] is None and pd.notna(mod_id):
                acc["module_id"] = int(mod_id)

        sorted_nbrs = sorted(
            nbr_agg.items(),
            key=lambda kv: (len(kv[1]["seed_links"]), kv[1]["max_prob"], kv[1]["sum_prob"]),
            reverse=True,
        )[:k]
        nbr_eids = [kv[0] for kv in sorted_nbrs]

        hg_map = {}
        gen_map = {}
        drugs_by_eid = {}
        if nbr_eids or seed_eids:
            all_q = list(dict.fromkeys(seed_eids + nbr_eids))
            ph_all = ",".join("?" for _ in all_q)
            hg_rows = pd.read_sql(
                f"SELECT entrez_id, hgnc_symbol, ensembl_id, in_l1000 FROM human_genes WHERE entrez_id IN ({ph_all})",
                con, params=all_q,
            )
            hg_map = hg_rows.set_index("entrez_id").to_dict("index")

            if _sqlite_table_exists(con, "target_genetics_human"):
                tg_rows = pd.read_sql(
                    f"SELECT entrez_id, scorecard_tier, scorecard_score, consensus_risk_dir, gnomad_loeuf "
                    f"FROM target_genetics_human WHERE entrez_id IN ({ph_all})",
                    con, params=all_q,
                )
                gen_map = tg_rows.set_index("entrez_id").to_dict("index")

            dt_rows = pd.read_sql(
                f"SELECT DISTINCT entrez_id, pert_id, moa FROM drug_targets WHERE entrez_id IN ({ph_all})",
                con, params=all_q,
            )
            if not dt_rows.empty:
                cp = store.compounds[~store.compounds.index.duplicated(keep="first")]
                for r in dt_rows.to_dict("records"):
                    pid = r["pert_id"]
                    cname = clean_val(cp.loc[pid]["pert_iname"]) if pid in cp.index else pid
                    cphase = clean_val(cp.loc[pid]["clinical_phase"]) if pid in cp.index else None
                    drugs_by_eid.setdefault(str(r["entrez_id"]), []).append({
                        "pert_id": pid,
                        "pert_iname": cname,
                        "moa": clean_val(r.get("moa")),
                        "clinical_phase": cphase,
                    })

        neighbors = []
        for ne, info in sorted_nbrs:
            meta = hg_map.get(ne, {})
            tg = gen_map.get(ne, {})
            ndrugs = drugs_by_eid.get(ne, [])
            neighbors.append({
                "entrez_id": ne,
                "hgnc_symbol": meta.get("hgnc_symbol") or ne,
                "ensembl_id": clean_val(meta.get("ensembl_id")),
                "in_l1000": int(meta.get("in_l1000") or 0),
                "max_posterior_prob": round(info["max_prob"], 5),
                "n_seed_links": len(info["seed_links"]),
                "connected_seeds": [hg_map.get(se, {}).get("hgnc_symbol") or se for se in sorted(info["seed_links"])],
                "module_id": _clean_int(info["module_id"]),
                "scorecard_tier": clean_val(tg.get("scorecard_tier")),
                "scorecard_score": _clean_float(tg.get("scorecard_score")),
                "consensus_risk_dir": _clean_int(tg.get("consensus_risk_dir")),
                "gnomad_loeuf": _clean_float(tg.get("gnomad_loeuf")),
                "n_targeting_drugs": len(ndrugs),
                "targeting_drugs": ndrugs[:8],
            })

        keep_set = seed_set | set(nbr_eids)
        sub_edges = (
            edge_df[edge_df["nbr_eid"].isin(keep_set)]
            .sort_values("posterior_prob", ascending=False)
            .drop_duplicates(subset=["seed_eid", "nbr_eid"])
            .head(250)
        )
        edges_out = [
            {
                "context_tissue": ct,
                "source_entrez": se,
                "source_symbol": hg_map.get(se, {}).get("hgnc_symbol") or se,
                "target_entrez": ne,
                "target_symbol": hg_map.get(ne, {}).get("hgnc_symbol") or ne,
                "posterior_prob": round(float(p), 5),
                "module_id": _clean_int(m),
            }
            for ct, se, ne, p, m in zip(
                sub_edges["context_tissue"],
                sub_edges["seed_eid"],
                sub_edges["nbr_eid"],
                sub_edges["posterior_prob"],
                sub_edges["module_id"],
            )
        ]
    finally:
        con.close()

    return {
        "context": ctx,
        "min_prob": min_p,
        "seeds": seeds,
        "missing_genes": missing,
        "neighbors": neighbors,
        "edges": edges_out,
        "edge_semantics": "undirected_human_functional_association",
        "provenance": {
            "species": "Homo sapiens",
            "ncbi_taxon_id": 9606,
            "source": "HumanBase (Flatiron Institute, CC BY 4.0)",
        },
    }


def get_target_mechanism_edges(symbol: str) -> dict:
    """Return raw per-(compound, target, source) mechanism/activity edges preserving conflicts."""
    store = get_store()
    hgene = store.resolve_human_gene(symbol)
    if hgene is None:
        raise LookupError(f"human gene not found: {symbol}")
    eid = str(hgene["entrez_id"])
    hgnc_sym = str(hgene["hgnc_symbol"])

    con = store.db()
    try:
        if not _sqlite_table_exists(con, "target_mechanism_edges"):
            return {
                "gene": clean_record_dict(hgene),
                "table_available": False,
                "edge_count": 0,
                "edges": [],
                "note": "target_mechanism_edges table is absent in this store build",
            }
        df = pd.read_sql(
            "SELECT * FROM target_mechanism_edges WHERE entrez_id = ? OR UPPER(hgnc_symbol) = ?",
            con,
            params=(eid, hgnc_sym.upper()),
        )
    finally:
        con.close()

    edges = [clean_record_dict(r) for r in df.to_dict("records")]
    return {
        "gene": clean_record_dict(hgene),
        "table_available": True,
        "edge_count": len(edges),
        "edges": edges,
    }


def summarize_compound_target_direction(
    edges: list[dict],
    inchikey: str | None,
    inchikey14: str | None = None,
) -> dict:
    """Resolve compound-target functional direction strictly on full 27-char InChIKey.

    Never inherits pharmacology across stereoisomers (inchikey14-only matches are
    explicitly flagged as unverified) and never infers inhibitor/activator from
    binding endpoints (IC50/Ki/Kd) alone.
    """
    ik_full = str(inchikey).strip().upper() if isinstance(inchikey, str) and inchikey.strip() else None
    ik14 = (
        str(inchikey14).strip().upper()
        if isinstance(inchikey14, str) and inchikey14.strip()
        else (ik_full[:14] if ik_full and len(ik_full) >= 14 else None)
    )

    if not ik_full:
        return {
            "compound_functional_direction": "unknown",
            "evidence_level": "none",
            "matching_edges": [],
            "stereoisomer_mismatch_edges": [],
            "stereoisomer_warning": None,
        }

    exact_edges = [e for e in edges if str(e.get("inchikey") or "").strip().upper() == ik_full]
    ik14_only = []
    if not exact_edges and ik14:
        ik14_only = [
            e for e in edges
            if str(e.get("inchikey14") or "").strip().upper() == ik14
            and str(e.get("inchikey") or "").strip().upper() != ik_full
        ]

    if not exact_edges:
        warn = (
            f"Found {len(ik14_only)} edge(s) sharing InChIKey-14 ({ik14}) with different/unspecified stereochemistry; direction NOT inherited."
            if ik14_only else None
        )
        return {
            "compound_functional_direction": "unknown",
            "evidence_level": "stereoisomer_mismatch_unverified" if ik14_only else "none",
            "matching_edges": [],
            "stereoisomer_mismatch_edges": ik14_only,
            "stereoisomer_warning": warn,
        }

    dirs = set()
    for e in exact_edges:
        d = str(e.get("direction_class") or "unknown").lower()
        if d in {"activator", "inhibitor", "modulator", "conflicting"}:
            dirs.add(d)

    if not dirs:
        final_dir = "unknown"
        ev_lvl = "binding_or_unannotated_only"
    elif "conflicting" in dirs or ("activator" in dirs and "inhibitor" in dirs):
        final_dir = "conflicting"
        ev_lvl = "direct_edge_conflicting"
    elif len(dirs) == 1:
        final_dir = next(iter(dirs))
        ev_lvl = "direct_edge_curated"
    else:
        final_dir = "conflicting"
        ev_lvl = "direct_edge_mixed_modulator"

    return {
        "compound_functional_direction": final_dir,
        "evidence_level": ev_lvl,
        "matching_edges": exact_edges,
        "stereoisomer_mismatch_edges": [],
        "stereoisomer_warning": None,
    }


def get_target_therapeutic_direction(symbol: str) -> dict:
    """Synthesize target-level disease therapeutic direction from human genetics & scRNA."""
    tg = get_target_genetics(symbol)
    gen = tg.get("genetics") or {}
    expr = tg.get("kidney_expression") or {}
    hgene = tg.get("gene") or {}
    eid = str(hgene.get("entrez_id") or "")

    crd = _clean_int(gen.get("consensus_risk_dir"))
    loeuf = _clean_float(gen.get("gnomad_loeuf"))
    mendelian = gen.get("mendelian_renal_phenotypes") or []

    store = get_store()
    sc_up, sc_dn = 0, 0
    con = store.db()
    try:
        if _sqlite_table_exists(con, "sc_pathology_expr"):
            sc_df = pd.read_sql(
                "SELECT log2fc, fdr FROM sc_pathology_expr WHERE entrez_id = ? AND fdr < 0.05",
                con,
                params=(eid,),
            )
            if not sc_df.empty:
                sc_up = int((sc_df["log2fc"] > 0.25).sum())
                sc_dn = int((sc_df["log2fc"] < -0.25).sum())
    finally:
        con.close()

    reasons = []
    votes = set()
    if crd == 1:
        votes.add("inhibit")
        reasons.append("human_genetics_consensus_risk_dir=+1 (higher abundance/expression linked to renal risk)")
    elif crd == -1:
        votes.add("enhance")
        reasons.append("human_genetics_consensus_risk_dir=-1 (higher abundance/expression protective)")
    if mendelian:
        reasons.append(f"mendelian_renal_phenotypes_count={len(mendelian)}")
    if sc_up > 0 and sc_dn == 0:
        reasons.append(f"sc_pathology_expr_upregulated_comparisons={sc_up}")
    elif sc_dn > 0 and sc_up == 0:
        reasons.append(f"sc_pathology_expr_downregulated_comparisons={sc_dn}")
    elif sc_up > 0 and sc_dn > 0:
        reasons.append(f"sc_pathology_expr_mixed (up={sc_up}, dn={sc_dn})")

    if len(votes) == 1:
        direction = next(iter(votes))
    elif len(votes) > 1:
        direction = "conflicting"
    else:
        direction = "unknown"

    safety_ceiling = None
    if loeuf is not None and loeuf < 0.35:
        safety_ceiling = f"High LoF constraint (gnomAD LOEUF={loeuf:.3f} < 0.35); avoid unselective systemic complete blockade"

    return {
        "symbol": hgene.get("hgnc_symbol") or symbol,
        "entrez_id": eid,
        "disease_therapeutic_direction": direction,
        "consensus_risk_dir": crd,
        "scorecard_tier": gen.get("scorecard_tier"),
        "gnomad_loeuf": loeuf,
        "tissue_specificity_class": expr.get("tissue_specificity_class"),
        "safety_ceiling_note": safety_ceiling,
        "rationale": reasons,
    }


def get_target_bidirectional_perturbation(symbol: str, pert_ids: list[str]) -> dict[str, dict]:
    """Supplemental-only bidirectional LoF (trt_xpr/sh) vs GoF (trt_oe/lig) cosine cues for L1000-profiled compounds."""
    valid_pids = [p for p in pert_ids if p]
    if not valid_pids:
        return {}
    store = get_store()
    if store.is_lite:
        hits = target_mimicry_top(symbol, top_k=200)
        sim_map = {h["pert_id"]: float(h["similarity"]) for h in hits}
        out = {}
        for pid in valid_pids:
            if pid in sim_map:
                out[pid] = {
                    "lof_mimicry_cosine": round(sim_map[pid], 4),
                    "gof_mimicry_cosine": None,
                    "note": "Supplemental transcriptomic mimicry only; never standalone proof of direct binding or mechanism",
                }
        return out

    sym_upper = symbol.strip().upper()
    genetic = store.genetic_index_map()
    sub = genetic[genetic["pert_iname"].fillna("").str.upper() == sym_upper]
    if sub.empty:
        return {}
    lof_rows = sub[sub["pert_type"].isin(["trt_xpr", "trt_sh", "trt_sh.cgs", "trt_sh.css"])]["matrix_row_idx"].astype(int).tolist()[:3]
    gof_rows = sub[sub["pert_type"].isin(["trt_oe", "trt_lig"])]["matrix_row_idx"].astype(int).tolist()[:3]
    if not lof_rows and not gof_rows:
        return {}

    gen_mat = np.load(store.store / "matrices" / "genetic_consensus.npy", mmap_mode="r")
    pan = store.matrix("pan")
    cp_map = dict(zip(store.cp_index["pert_id"], store.cp_index["matrix_row_idx"]))

    lof_vec = np.mean([np.asarray(gen_mat[r], dtype=np.float32) for r in lof_rows], axis=0) if lof_rows else None
    gof_vec = np.mean([np.asarray(gen_mat[r], dtype=np.float32) for r in gof_rows], axis=0) if gof_rows else None

    def _cos(a, b):
        return float(np.dot(a, b) / ((np.linalg.norm(a) * np.linalg.norm(b)) + 1e-9))

    out = {}
    for pid in valid_pids:
        r_idx = cp_map.get(pid)
        if r_idx is None:
            continue
        cvec = np.asarray(pan[int(r_idx)], dtype=np.float32)
        out[pid] = {
            "lof_mimicry_cosine": round(_cos(cvec, lof_vec), 4) if lof_vec is not None else None,
            "gof_mimicry_cosine": round(_cos(cvec, gof_vec), 4) if gof_vec is not None else None,
            "note": "Supplemental transcriptomic mimicry only; never standalone proof of direct binding or mechanism",
        }
    return out
