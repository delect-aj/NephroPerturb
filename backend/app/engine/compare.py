"""Head-to-head renal pathway, module, and NephroSafe comparison engine."""
import numpy as np
import pandas as pd

from ..core.store import get_store
from .lookup import clean_val

KEY_PATHWAYS = ("TGFb", "NFkB", "JAK-STAT", "Hypoxia", "MAPK", "PI3K", "TNFa", "p53")
KEY_MODULES = (
    "ECM_fibrosis",
    "Podocyte_slit",
    "PT_FAO_mito",
    "Inflammation_NFkB",
    "Tubular_injury_KIM1",
    "TGFb_SMAD",
    "RAAS",
    "Ferroptosis_pyroptosis",
    "ER_stress_UPR",
)


def _extract_functional_vectors(store, pid: str, row_idx: int) -> tuple[dict, dict]:
    """Return full (progeny_dict, renal_modules_dict) for one compound."""
    progeny, modules = {}, {}
    if store.is_lite:
        fblk = store.lite_func_block("pan")
        f_row = row_idx
        for name, target_dict in (("progeny", progeny), ("renal_modules", modules)):
            cols = [str(c) for c in fblk[f"{name}_cols"]]
            vals = fblk[f"{name}_raw"][f_row].astype(float)
            for col, val in zip(cols, vals):
                target_dict[col] = round(float(val), 3)
    else:
        for name, target_dict in (("progeny", progeny), ("renal_modules", modules)):
            frame = store.func_matrix(name)
            if pid in frame.index:
                for k, v in frame.loc[pid].astype(float).items():
                    short = k.split("_", 1)[1] if "_" in k else k
                    target_dict[short] = round(float(v), 3)
    return progeny, modules


def _extract_top_genes(store, row_idx: int, k: int = 5) -> tuple[list[dict], list[dict]]:
    genes = store.genes
    if store.is_lite:
        tg = store.lite_top_genes()
        n = min(int(k), tg["up_idx"].shape[1])
        up = [
            {"symbol": str(genes["symbol"].iloc[int(tg["up_idx"][row_idx, j])]),
             "z": round(float(tg["up_z"][row_idx, j]), 2)}
            for j in range(n)
        ]
        dn = [
            {"symbol": str(genes["symbol"].iloc[int(tg["dn_idx"][row_idx, j])]),
             "z": round(float(tg["dn_z"][row_idx, j]), 2)}
            for j in range(n)
        ]
        return up, dn
    matrix = store.matrix("pan")
    profile = np.asarray(matrix[row_idx])
    order = np.argsort(-profile)
    up = [{"symbol": str(genes["symbol"].iloc[i]), "z": round(float(profile[i]), 2)}
          for i in order[:k]]
    dn = [{"symbol": str(genes["symbol"].iloc[i]), "z": round(float(profile[i]), 2)}
          for i in order[::-1][:k]]
    return up, dn


def compare_compounds(tokens: list[str]) -> dict:
    """Resolve 2-4 compounds and compare safety, pathways, modules, and perturbation genes."""
    if not tokens or len(tokens) < 2:
        raise ValueError("Provide at least 2 compounds to compare.")
    store = get_store()
    seen_pids = set()
    items = []
    missing = []
    con = store.db()
    try:
        for raw_tok in tokens[:6]:
            tok = str(raw_tok or "").strip()
            if not tok:
                continue
            comp = store.get_compound_detail(tok)
            if comp is None:
                missing.append(tok)
                continue
            pid = str(comp["pert_id"])
            if pid in seen_pids:
                continue
            seen_pids.add(pid)
            row_idx = int(comp["matrix_row_idx"])
            progeny, modules = _extract_functional_vectors(store, pid, row_idx)
            up_g, dn_g = _extract_top_genes(store, row_idx, k=5)
            targets = pd.read_sql(
                "SELECT target_symbol FROM drug_targets WHERE pert_id = ?",
                con, params=(pid,),
            )["target_symbol"].dropna().astype(str).tolist()
            td_prob = clean_val(comp.get("tdiki_prob"))
            diril = clean_val(comp.get("diril_label"))
            td_3d = clean_val(comp.get("tdiki_3d"))
            td_tr = clean_val(comp.get("tdiki_transporter"))
            td_indom = clean_val(comp.get("tdiki_in_domain"))
            items.append({
                "pert_id": pid,
                "pert_iname": clean_val(comp.get("pert_iname")) or pid,
                "inchikey": clean_val(comp.get("inchikey")),
                "clinical_phase": clean_val(comp.get("clinical_phase")) or "Preclinical/Unknown",
                "moa": clean_val(comp.get("moa")) or "—",
                "targets": targets[:10],
                "tdiki_tier": clean_val(comp.get("tdiki_tier")) or "NA",
                "tdiki_prob": None if td_prob is None else round(float(td_prob), 3),
                "tdiki_3d": None if td_3d is None else round(float(td_3d), 3),
                "tdiki_transporter": None if td_tr is None else round(float(td_tr), 3),
                "tdiki_in_domain": None if td_indom is None else bool(int(td_indom)),
                "diril_label": None if diril is None else int(diril),
                "qed": None if clean_val(comp.get("qed")) is None else round(float(comp["qed"]), 3),
                "mw": None if clean_val(comp.get("mw")) is None else round(float(comp["mw"]), 1),
                "n_sigs": int(comp.get("n_sigs") or 0),
                "progeny": {k: progeny.get(k) for k in KEY_PATHWAYS if k in progeny},
                "renal_modules": {k: modules.get(k) for k in KEY_MODULES if k in modules},
                "top_up_genes": up_g,
                "top_down_genes": dn_g,
            })
            if len(items) >= 4:
                break
    finally:
        con.close()

    if len(items) < 2:
        raise LookupError(
            f"Need at least 2 resolved compounds to compare (resolved={len(items)}, missing={missing})."
        )

    # Enrich with CG-MetaFormer metabolic rescue & precomputed/cached 41-ADMET summary (fast non-blocking)
    try:
        from .glycolipid import get_glycolipid_engine
        gl_res = get_glycolipid_engine().profile_compounds_metabolic_rescue([c["pert_id"] for c in items])
        gl_by_pid = {x["pert_id"]: x for x in gl_res.get("compounds") or []}
        for c in items:
            g = gl_by_pid.get(c["pert_id"])
            if g:
                c["metabolic_rescue"] = {
                    "risk_reduction": g["risk_reduction"],
                    "d_M2_FAO": g["d_M2"],
                    "d_M5_Lipotox_Fibrosis": g["d_M5"],
                    "quadrant": g.get("quadrant"),
                }
    except Exception:
        pass

    try:
        from .drug_activity import audit_admet_41
        aud = audit_admet_41([c["pert_id"] for c in items], run_live_if_missing=False)
        aud_by_id = {r["compound_id"]: r for r in aud.get("records") or []}
        for c in items:
            a = aud_by_id.get(c["pert_id"])
            if a:
                c["admet_summary"] = {
                    "verdict": a.get("admet_verdict"),
                    "red_flags": a.get("red_flags") or [],
                    "traffic_lights": a.get("traffic_lights") or {},
                    "summary_metrics": a.get("summary_metrics") or {},
                }
    except Exception:
        pass

    # Compute highlights deterministically
    safe_pool = [
        c for c in items
        if c["tdiki_tier"] in ("Low", "Moderate") and c["diril_label"] != 1
    ] or items
    safest = min(
        items,
        key=lambda c: (
            1 if c["diril_label"] == 1 else 0,
            c["tdiki_prob"] if c["tdiki_prob"] is not None else 0.5,
        ),
    )
    best_antifibrotic = min(
        safe_pool,
        key=lambda c: (
            c["renal_modules"].get("ECM_fibrosis", 0.0)
            + c["renal_modules"].get("TGFb_SMAD", 0.0)
        ),
    )
    best_podocyte = max(
        safe_pool,
        key=lambda c: (
            c["renal_modules"].get("Podocyte_slit", 0.0)
            + c["renal_modules"].get("PT_FAO_mito", 0.0)
        ),
    )
    return {
        "compounds": items,
        "missing": missing,
        "highlights": {
            "safest_kidney": safest["pert_iname"],
            "best_antifibrotic": best_antifibrotic["pert_iname"],
            "best_podocyte_metabolic": best_podocyte["pert_iname"],
        },
    }


def _rdkit_murcko_and_tanimoto(smi_a: str | None, smi_b: str | None) -> tuple[bool | None, float | None]:
    if not smi_a or not smi_b:
        return None, None
    try:
        from rdkit import Chem, DataStructs
        from rdkit.Chem import rdFingerprintGenerator
        from rdkit.Chem.Scaffolds import MurckoScaffold

        ma = Chem.MolFromSmiles(smi_a)
        mb = Chem.MolFromSmiles(smi_b)
        if ma is None or mb is None:
            return None, None
        sa = MurckoScaffold.MurckoScaffoldSmiles(mol=ma)
        sb = MurckoScaffold.MurckoScaffoldSmiles(mol=mb)
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        tani = float(DataStructs.TanimotoSimilarity(gen.GetFingerprint(ma), gen.GetFingerprint(mb)))
        return (sa != sb), round(tani, 4)
    except Exception:
        return None, None


def _ep_val(admet_rec: dict | None, ep_id: str) -> float | None:
    if not admet_rec:
        return None
    ep = (admet_rec.get("endpoints") or {}).get(ep_id) or {}
    if ep.get("status") != "evaluated":
        return None
    v = ep.get("value")
    return None if v is None else float(v)


def _direction_alignment(disease_dir: str, compound_dir: str) -> str:
    d = str(disease_dir or "unknown").lower()
    c = str(compound_dir or "unknown").lower()
    if c == "conflicting":
        return "conflicting"
    if d == "inhibit":
        if c == "inhibitor":
            return "aligned"
        if c == "activator":
            return "opposite"
    elif d == "enhance":
        if c == "activator":
            return "aligned"
        if c == "inhibitor":
            return "opposite"
    if c in {"activator", "inhibitor", "modulator"} and d in {"unknown", "conflicting"}:
        return "direction_observed_target_unknown"
    return "unknown"


def _build_validation_loop(target_symbol: str, pocket_id: str | None, compound_dir: str, contacts: list[dict]) -> list[dict[str, str]]:
    top_res = ", ".join(c["residue"] for c in (contacts or [])[:4]) or "predicted pocket residues"
    return [
        {
            "step": "1_direct_binding",
            "title": "Direct Physical Binding Confirmation",
            "assay": f"SPR, MST, or CETSA/DSF against recombinant human {target_symbol} protein (orthogonal confirmation of computational docking pose at pocket {pocket_id or 'target_site'}).",
        },
        {
            "step": "2_functional_direction",
            "title": "Functional Concentration-Response & Directionality",
            "assay": (
                f"Cell-free or cellular functional concentration-response assay (EC50/IC50 and Emax) to establish activation vs inhibition "
                f"(current compound-target functional evidence: {compound_dir})."
            ),
        },
        {
            "step": "3_mechanistic_site",
            "title": "Site-Directed Mutagenesis / Competition",
            "assay": f"Mutagenesis of predicted contact residues ({top_res}) or tool-ligand competition assay to verify binding site specificity.",
        },
        {
            "step": "4_renal_safety_phenotype",
            "title": "Renal Cell Safety & Disease Phenotype Rescue",
            "assay": "Human proximal tubule (RPTEC/HK-2) & podocyte viability/KIM-1/transporter uptake validation plus kidney disease phenotype rescue.",
        },
    ]


def compare_screening_candidates(
    target_context: dict,
    candidates: list[dict],
    reference_records: list[dict],
    route: str = "known_target",
) -> dict:
    """Safety-first lexicographic ranking & same-protocol comparison for external screening runs.

    Guarantees:
    - Only user-library molecules (`is_reference_drug=False`) appear in `hits`.
    - Inactive or opposite-direction molecules CANNOT become preferred leads via low toxicity alone.
    - Within the same evidence/direction tier, safety & renal risk are prioritized first.
    - Same-protocol deltas against reference drugs output explicit advantages/regressions/unknowns.
    """
    disease_dir = str(target_context.get("disease_therapeutic_direction") or "unknown").lower()
    target_symbol = str(target_context.get("symbol") or "TARGET")

    user_cands = [c for c in candidates if not c.get("is_reference_drug")]
    refs = list(reference_records or [])

    scored_hits = []
    for c in user_cands:
        dock = c.get("docking") or {}
        aff = dock.get("vina_affinity_kcal_mol")
        le = dock.get("ligand_efficiency")
        has_clash = dock.get("has_steric_clash")
        contacts = dock.get("predicted_contacts") or []
        pocket_id = dock.get("pocket_id")

        mech = c.get("mechanism_evidence") or {}
        comp_dir = str(mech.get("compound_functional_direction") or "unknown").lower()
        align = _direction_alignment(disease_dir, comp_dir)

        td = c.get("tdiki") or {}
        td_pred = td.get("renal_injury_prediction") or {}
        td_prob = td_pred.get("tdiki_struct")
        td_conf_fail = bool(td.get("conformer_failed", False)) or (td_prob is None)
        td_ad = td.get("applicability_domain") or {}
        td_in_dom = bool(td_ad.get("in_domain", False))
        td_alerts = (td.get("alerts") or {}).get("nephro_alert_total")

        ad = c.get("admet") or {}
        ad_ok = ad.get("admet_status") in {"ok", "partial"}
        herg = _ep_val(ad, "hERG")
        dili = _ep_val(ad, "DILI")
        ames = _ep_val(ad, "AMES")
        clintox = _ep_val(ad, "ClinTox")
        cyp3a4 = _ep_val(ad, "CYP3A4_Veith")
        bioavail = _ep_val(ad, "Bioavailability_Ma")
        sol = _ep_val(ad, "Solubility_AqSolDB")
        bbb = _ep_val(ad, "BBB_Martins")

        binding_ok = (aff is not None) and (not bool(has_clash)) and (float(aff) <= -5.0)
        if align in {"opposite", "conflicting"} or bool(has_clash) or dock.get("docking_stage") == "failed":
            ev_tier = 3
            ev_label = "tier_4_disqualified_opposite_or_clash"
        elif align == "aligned" and binding_ok:
            ev_tier = 0
            ev_label = "tier_1_aligned_functional_and_binding"
        elif binding_ok and align in {"unknown", "direction_observed_target_unknown"}:
            ev_tier = 1
            ev_label = "tier_2_binding_pending_functional_validation"
        elif align == "aligned" and not binding_ok:
            ev_tier = 2
            ev_label = "tier_3_functional_aligned_weak_or_unverified_binding"
        else:
            ev_tier = 2
            ev_label = "tier_3_weak_or_blocked_structure"

        tox_vals = [x for x in (herg, dili, ames, clintox) if x is not None]
        mean_sys_tox = float(np.mean(tox_vals)) if tox_vals else 1.0
        renal_risk_sort = float(td_prob) if (td_prob is not None and not td_conf_fail) else 1.0

        # Reference deltas (same protocol only)
        ref_comparisons = []
        best_verdict = "no_reference_drugs" if not refs else "cannot_claim_mebetter"
        if route == "known_target" and refs:
            for ref in refs:
                r_td = ((ref.get("tdiki") or {}).get("renal_injury_prediction") or {}).get("tdiki_struct")
                r_alerts = ((ref.get("tdiki") or {}).get("alerts") or {}).get("nephro_alert_total")
                r_ad = ref.get("admet") or {}
                r_dock = ref.get("docking") or {}
                r_aff = r_dock.get("vina_affinity_kcal_mol")
                r_le = r_dock.get("ligand_efficiency")

                adv, reg, unk = [], [], []
                # Renal safety comparison (same frozen T-DIKI v3 struct protocol)
                if td_prob is not None and r_td is not None:
                    diff_td = float(td_prob) - float(r_td)
                    if diff_td <= -0.08:
                        adv.append(f"Lower predicted structural T-DIKI risk ({td_prob:.3f} vs ref {r_td:.3f})")
                    elif diff_td >= 0.08:
                        reg.append(f"Higher predicted structural T-DIKI risk ({td_prob:.3f} vs ref {r_td:.3f})")
                else:
                    unk.append("Structural T-DIKI comparison incomplete (missing/conformer_failed)")

                if td_alerts is not None and r_alerts is not None:
                    if int(td_alerts) < int(r_alerts):
                        adv.append(f"Fewer nephrotoxic SMARTS alerts ({td_alerts} vs {r_alerts})")
                    elif int(td_alerts) > int(r_alerts):
                        reg.append(f"More nephrotoxic SMARTS alerts ({td_alerts} vs {r_alerts})")

                # Systemic toxicity endpoints (lower is better)
                for ep_id, label, tol in (("hERG", "hERG block prob", 0.10), ("DILI", "DILI risk", 0.10), ("AMES", "Ames mutagenicity", 0.10), ("ClinTox", "ClinTox", 0.10)):
                    cv, rv = _ep_val(ad, ep_id), _ep_val(r_ad, ep_id)
                    if cv is not None and rv is not None:
                        if cv - rv <= -tol:
                            adv.append(f"Lower {label} ({cv:.3f} vs {rv:.3f})")
                        elif cv - rv >= tol:
                            reg.append(f"Higher {label} ({cv:.3f} vs {rv:.3f})")
                    else:
                        unk.append(f"{ep_id} not evaluated for both")

                # PK / DDI
                c3, r3 = _ep_val(ad, "CYP3A4_Veith"), _ep_val(r_ad, "CYP3A4_Veith")
                if c3 is not None and r3 is not None:
                    if c3 - r3 <= -0.15:
                        adv.append(f"Lower CYP3A4 inhibition ({c3:.3f} vs {r3:.3f})")
                    elif c3 - r3 >= 0.15:
                        reg.append(f"Higher CYP3A4 inhibition ({c3:.3f} vs {r3:.3f})")
                cs, rs = _ep_val(ad, "Solubility_AqSolDB"), _ep_val(r_ad, "Solubility_AqSolDB")
                if cs is not None and rs is not None:
                    if cs - rs >= 0.5:
                        adv.append(f"Higher predicted aqueous solubility ({cs:.2f} vs {rs:.2f} log mol/L)")
                    elif cs - rs <= -0.5:
                        reg.append(f"Lower predicted aqueous solubility ({cs:.2f} vs {rs:.2f} log mol/L)")

                # Potency / Ligand Efficiency (same docking protocol)
                if aff is not None and r_aff is not None:
                    if float(aff) <= float(r_aff) - 0.5:
                        adv.append(f"Stronger predicted Vina affinity ({aff:.2f} vs {r_aff:.2f} kcal/mol)")
                    elif float(aff) >= float(r_aff) + 1.0:
                        reg.append(f"Weaker predicted Vina affinity ({aff:.2f} vs {r_aff:.2f} kcal/mol)")
                else:
                    unk.append("Binding affinity comparison unavailable for one or both molecules")

                novel_scaf, tani = _rdkit_murcko_and_tanimoto(c.get("canonical_smiles"), ref.get("canonical_smiles"))
                if novel_scaf is True and tani is not None and tani < 0.6:
                    adv.append(f"Novel Murcko scaffold (ECFP4 Tanimoto={tani:.3f} vs {ref.get('compound_id')})")

                has_safety_adv = any(("T-DIKI" in a or "SMARTS" in a or "hERG" in a or "DILI" in a or "AMES" in a or "ClinTox" in a) for a in adv)
                if ev_tier >= 2 or not adv:
                    v = "cannot_claim_mebetter"
                elif has_safety_adv and not reg:
                    v = "safety_preferred_candidate"
                elif adv and not reg:
                    v = "pk_or_potency_preferred_candidate"
                else:
                    v = "tradeoff_candidate"

                ref_comparisons.append({
                    "reference_id": ref.get("compound_id"),
                    "reference_name": ref.get("compound_name") or ref.get("compound_id"),
                    "ecfp4_tanimoto": tani,
                    "novel_murcko_scaffold": novel_scaf,
                    "verdict": v,
                    "advantages": adv,
                    "regressions": reg,
                    "unknowns": unk,
                })

            # Overall verdict across references (use closest/primary reference)
            primary_ref = ref_comparisons[0]
            best_verdict = primary_ref["verdict"]

        if ev_tier >= 2:
            best_verdict = "cannot_claim_mebetter" if refs else "no_reference_drugs"

        # Lexicographic sort key:
        # 1. Evidence & direction tier (0 best -> 3 disqualified)
        # 2. Renal safety first: valid T-DIKI before missing, lower tdiki_struct, in-domain preferred, fewer alerts
        # 3. Systemic safety: admet ok, lower mean systemic tox (hERG/DILI/AMES/ClinTox)
        # 4. Potency / LE: higher LE, lower Vina affinity
        # 5. CYP3A4 & bioavailability
        sort_key = (
            ev_tier,
            1 if td_conf_fail else 0,
            round(renal_risk_sort, 4),
            0 if td_in_dom else 1,
            int(td_alerts) if td_alerts is not None else 99,
            0 if ad_ok else 1,
            round(mean_sys_tox, 4),
            round(-(float(le) if le is not None else 0.0), 4),
            round(float(aff) if aff is not None else 0.0, 3),
            round(float(cyp3a4) if cyp3a4 is not None else 0.5, 4),
            -(float(bioavail) if bioavail is not None else 0.0),
        )

        scored_hits.append({
            "compound_id": c.get("compound_id"),
            "canonical_smiles": c.get("canonical_smiles"),
            "inchikey": c.get("inchikey"),
            "inchikey14": c.get("inchikey14"),
            "desalted": c.get("desalted"),
            "stereo_specified": c.get("stereo_specified"),
            "is_reference_drug": False,
            "evidence_tier": ev_tier,
            "evidence_tier_label": ev_label,
            "disease_therapeutic_direction": disease_dir,
            "compound_functional_direction": comp_dir,
            "direction_alignment": align,
            "functional_evidence_level": mech.get("evidence_level"),
            "stereoisomer_warning": mech.get("stereoisomer_warning"),
            "matching_mechanism_edges": mech.get("matching_edges") or [],
            "supplemental_perturbation_cues": c.get("supplemental_perturbation"),
            "computational_binding_hypothesis": dock,
            "renal_safety_and_transporters": td,
            "general_admet": ad,
            "reference_comparisons": ref_comparisons,
            "me_better_verdict": best_verdict,
            "recommended_validation_loop": _build_validation_loop(target_symbol, pocket_id, comp_dir, contacts),
            "_sort_key": sort_key,
        })

    scored_hits.sort(key=lambda x: x["_sort_key"])
    for idx, item in enumerate(scored_hits, start=1):
        item.pop("_sort_key", None)
        item["rank"] = idx

    return {
        "route": route,
        "target_symbol": target_symbol,
        "disease_therapeutic_direction": disease_dir,
        "n_hits": len(scored_hits),
        "n_references": len(refs),
        "hits": scored_hits,
        "reference_benchmarks": refs,
    }
