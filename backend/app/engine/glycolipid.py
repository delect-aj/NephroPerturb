"""CG-MetaFormer / NephroGlycoLipid Runtime Engine (Zero-PyTorch NumPy-Lite + Benchmarks).

Provides:
1. Track-T early metabolic risk & 5-module/96-metabolite prediction from RNA/DEG/cohort inputs.
2. Track-G germline DNA baseline risk + optional Age/Sex/BMI calibration (pure DNA invariance).
3. Dual-benefit therapeutic rescue screening (RTPS + CG-MetaFormer + T-DIKI) across 6,163 renal-active drugs.
4. Precomputed Manuscript benchmark access for the /metabolic-risk web console.
"""
from __future__ import annotations

import io
import math
import os
from pathlib import Path
import threading
from typing import Any, Literal, Sequence

import numpy as np
import pandas as pd

from ..core.store import get_store

ASSETS_DIR = Path(__file__).resolve().parents[2] / "assets"
GL_DIR = Path(os.environ.get("NEPHRO_GL_ASSETS", str(ASSETS_DIR / "glycolipid")))
GL_DATA_DIR = Path(os.environ.get("NEPHRO_GL_DATA", str(ASSETS_DIR / "cg_metaformer_data")))

TISSUE_MAP = {
    "kidney_biopsy": 0,
    "urine_sediment": 1,
    "blood_pbmc": 2,
    "in_vitro": 3,
    "germline_dna": 4,
}

MODULE_KEYS = [
    "M1_HepatoRenal_Lipid_IR",
    "M2_Tubular_FAO_OrgAcid",
    "M3_Urate_Purine_Endo",
    "M4_AA_Detox_Redox",
    "M5_Lipotoxicity_Fibrosis",
]

MODULE_LABELS = {
    "M1_HepatoRenal_Lipid_IR": "Hepato-Renal Lipid & Insulin Resistance",
    "M2_Tubular_FAO_OrgAcid": "Tubular Fatty Acid Oxidation & Organic Acids",
    "M3_Urate_Purine_Endo": "Urate, Purine & Endothelial Stress",
    "M4_AA_Detox_Redox": "Amino Acid Detoxification & Redox",
    "M5_Lipotoxicity_Fibrosis": "Lipotoxicity & Fibrosis",
}

_LOCK = threading.Lock()
_ENGINE_CACHE: "GlycoLipidEngine | None" = None


def _np_erf(z: np.ndarray) -> np.ndarray:
    x = np.abs(z).astype(np.float32)
    t = np.float32(1.0) / (np.float32(1.0) + np.float32(0.3275911) * x)
    poly = (
        ((((np.float32(1.061405429) * t - np.float32(1.453152027)) * t + np.float32(1.421413741)) * t - np.float32(0.284496736)) * t + np.float32(0.254829592)) * t
    )
    y = np.float32(1.0) - poly * np.exp(-x * x)
    return np.where(z < np.float32(0.0), -y, y).astype(np.float32)


def _np_gelu(x: np.ndarray) -> np.ndarray:
    return np.float32(0.5) * x * (np.float32(1.0) + _np_erf(x * np.float32(0.7071067811865475)))


def _np_layernorm(x: np.ndarray, w: np.ndarray, b: np.ndarray, eps: float = 1e-6) -> np.ndarray:
    mean = x.mean(axis=-1, keepdims=True)
    var = x.var(axis=-1, keepdims=True)
    return (x - mean) / np.sqrt(var + np.float32(eps)) * w + b


def _np_linear(x: np.ndarray, w: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.matmul(x, w.T) + b


def _np_sigmoid(x: np.ndarray) -> np.ndarray:
    return np.float32(1.0) / (np.float32(1.0) + np.exp(-np.clip(x, -40.0, 40.0)))


def _signed_percentile_tau(score: float, bg_sorted: np.ndarray | None) -> float:
    if bg_sorted is None or len(bg_sorted) == 0:
        return float(np.clip((score - 0.5) * 200.0, -100.0, 100.0))
    idx = int(np.searchsorted(bg_sorted, score, side="right"))
    pct = idx / float(len(bg_sorted))
    return float(round((pct - 0.5) * 200.0, 2))


def _tokenize_expression_numpy(
    x_expr: np.ndarray,
    obs_mask: np.ndarray,
    causal_score: np.ndarray | None = None,
    num_steps: int = 1600,
    causal_sel_boost: float = 0.0,
    alpha_rank: float = 0.35,
    tanh_div: float = 2.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Within-sample signed quantile rank + amplitude-preserving tanh hybrid + descending Top-K sort (pad=0)."""
    x_arr = np.asarray(x_expr, dtype=np.float32)
    m_arr = np.asarray(obs_mask, dtype=np.float32)
    n, g = x_arr.shape
    k_len = min(int(num_steps), g)

    if causal_score is not None and causal_sel_boost > 0.0:
        c_mult = 1.0 + float(causal_sel_boost) * np.asarray(causal_score, dtype=np.float32)
    else:
        c_mult = np.ones(g, dtype=np.float32)

    gene_ids = np.zeros((n, k_len), dtype=np.int64)
    weights = np.zeros((n, k_len), dtype=np.float32)
    masks = np.zeros((n, k_len), dtype=np.float32)

    inv_div = np.float32(1.0 / max(1e-4, float(tanh_div)))
    a_r = np.float32(alpha_rank)
    a_z = np.float32(1.0 - alpha_rank)

    for i in range(n):
        x = x_arr[i] * m_arr[i]
        nz = np.where(np.abs(x) > 1e-8)[0]
        if len(nz) == 0:
            continue
        vals = x[nz].astype(np.float32)
        mu = float(vals.mean())
        rms = float(np.sqrt(np.mean(vals ** 2))) + 1e-6
        if abs(mu) > 0.75 or rms > 3.5:
            vals_std = (vals - mu) / (float(vals.std()) + 1e-6)
        else:
            vals_std = vals

        av = np.abs(vals_std)
        if float(av.max() - av.min()) < 1e-5:
            q_rank = np.sign(vals_std).astype(np.float32)
        else:
            order_r = np.argsort(av, kind="mergesort")
            ranks = np.empty(len(av), dtype=np.float32)
            ranks[order_r] = np.arange(1, len(av) + 1, dtype=np.float32)
            s_av = av[order_r]
            if np.any(s_av[1:] == s_av[:-1]):
                _, inv, cnt = np.unique(av, return_inverse=True, return_counts=True)
                csum = np.cumsum(cnt)
                avg_r = (csum - (cnt - 1) * 0.5).astype(np.float32)
                ranks = avg_r[inv]
            q_rank = (np.sign(vals_std) * (ranks / float(len(av)))).astype(np.float32)

        z_amp = np.tanh(vals_std * inv_div).astype(np.float32)
        w_all = (a_r * q_rank + a_z * z_amp).astype(np.float32)
        sel_sc = av * c_mult[nz]
        if len(nz) > k_len:
            order = np.argsort(-sel_sc, kind="mergesort")[:k_len]
        else:
            order = np.argsort(-sel_sc, kind="mergesort")
        L = len(order)
        gene_ids[i, :L] = nz[order] + 1
        weights[i, :L] = w_all[order]
        masks[i, :L] = 1.0
    return gene_ids, weights, masks


class NumpyLiteEngine:
    """Zero-PyTorch exact float32 NumPy runtime for CG-MetaFormer Multi-Scale Ensemble."""

    def __init__(self, npz_path: Path | str):
        data = np.load(npz_path)
        self.W = {k: data[k] for k in data.files}
        data.close()
        self.n_genes = int(self.W["cfg_n_genes"])
        self.num_steps = int(self.W["cfg_num_steps"])
        self.n_layers = int(self.W["cfg_n_layers"])
        self.n_heads = int(self.W["cfg_n_heads"])
        self.n_members = int(self.W["cfg_n_members"])
        if "cfg_member_ks" in self.W:
            self.member_ks = [int(k) for k in self.W["cfg_member_ks"].tolist()]
        else:
            self.member_ks = [self.num_steps] * self.n_members
        self.linear_branch = bool(int(self.W["cfg_linear_branch"]))
        self.causal_sel_boost = float(self.W["cfg_causal_sel_boost"])
        self.alpha_rank = float(self.W["cfg_alpha_rank"])
        self.tanh_div = float(self.W["cfg_tanh_div"])
        self.use_val_z_align = bool(int(self.W["cfg_use_val_z_align"])) if "cfg_use_val_z_align" in self.W else False
        self.trim_frac = float(self.W["cfg_trim_frac"])
        raw_c = self.W["cfg_combiner"].item()
        self.combiner = raw_c.decode("ascii") if isinstance(raw_c, (bytes, bytearray)) else str(raw_c)
        self.lse_beta = float(self.W["cfg_lse_beta"])
        self.head_hidden = int(self.W["cfg_head_hidden"])

    def _run_member(self, m_idx: int, gene_ids: np.ndarray, weights: np.ndarray, masks: np.ndarray):
        W = self.W
        p = f"members.{m_idx}"
        B = gene_ids.shape[0]
        L_eff = min(self.member_ks[m_idx], max(1, int(masks.sum(axis=1).max())))
        g_s, w_s, m_s = gene_ids[:, :L_eff], weights[:, :L_eff], masks[:, :L_eff]
        w = w_s * m_s
        n_valid = np.maximum(m_s.sum(axis=1, keepdims=True), np.float32(1.0))
        e_tok = W[f"{p}.embedding.weight"][g_s] * w[:, :, None]
        h_sum = _np_layernorm(e_tok.sum(axis=1) / np.sqrt(n_valid), W[f"{p}.sum_ln.weight"], W[f"{p}.sum_ln.bias"])

        val_in = np.stack([w, np.abs(w)], axis=-1)
        x = (e_tok + _np_linear(val_in, W[f"{p}.val_proj.weight"], W[f"{p}.val_proj.bias"])) * m_s[:, :, None]
        key_pad = (m_s == 0)
        H = self.n_heads
        D = x.shape[-1]
        Dh = D // H

        for li in range(self.n_layers):
            lp = f"{p}.layers.{li}"
            q = _np_linear(x, W[f"{lp}.WQ.weight"], W[f"{lp}.WQ.bias"]).reshape(B, L_eff, H, Dh).transpose(0, 2, 1, 3)
            k = _np_linear(x, W[f"{lp}.WK.weight"], W[f"{lp}.WK.bias"]).reshape(B, L_eff, H, Dh).transpose(0, 2, 1, 3)
            v = _np_linear(x, W[f"{lp}.WV.weight"], W[f"{lp}.WV.bias"]).reshape(B, L_eff, H, Dh).transpose(0, 2, 1, 3)
            scores = np.matmul(q, k.transpose(0, 1, 3, 2)) / np.float32(math.sqrt(Dh))
            scores = np.where(key_pad[:, None, None, :], np.float32(-1e9), scores)
            smax = scores.max(axis=-1, keepdims=True)
            ex = np.exp(scores - smax)
            attn = ex / (ex.sum(axis=-1, keepdims=True) + np.float32(1e-12))
            ctx = np.matmul(attn, v).transpose(0, 2, 1, 3).reshape(B, L_eff, D)
            out_a = _np_linear(ctx, W[f"{lp}.out_proj.weight"], W[f"{lp}.out_proj.bias"])
            x = _np_layernorm(x + out_a, W[f"{lp}.layernorm1.weight"], W[f"{lp}.layernorm1.bias"])
            ff = _np_linear(_np_gelu(_np_linear(x, W[f"{lp}.ffn.0.weight"], W[f"{lp}.ffn.0.bias"])), W[f"{lp}.ffn.3.weight"], W[f"{lp}.ffn.3.bias"])
            x = _np_layernorm(x + ff, W[f"{lp}.layernorm2.weight"], W[f"{lp}.layernorm2.bias"])

        pa_logits = _np_linear(x, W[f"{p}.pool_attn.weight"], W[f"{p}.pool_attn.bias"]).squeeze(-1)
        pa_logits = np.where(key_pad, np.float32(-1e9), pa_logits)
        pa_max = pa_logits.max(axis=-1, keepdims=True)
        pa_ex = np.exp(pa_logits - pa_max)
        pa_w = pa_ex / (pa_ex.sum(axis=-1, keepdims=True) + np.float32(1e-12))
        h_ap = (x * pa_w[:, :, None]).sum(axis=1)
        pooled = np.concatenate([h_sum, h_ap], axis=-1)

        if self.head_hidden > 0:
            logit = _np_linear(_np_gelu(_np_linear(pooled, W[f"{p}.mlp.0.weight"], W[f"{p}.mlp.0.bias"])), W[f"{p}.mlp.3.weight"], W[f"{p}.mlp.3.bias"])
        else:
            logit = _np_linear(pooled, W[f"{p}.mlp.0.weight"], W[f"{p}.mlp.0.bias"])
        if self.linear_branch:
            z_lin = (W[f"{p}.lin_w"][g_s] * w).sum(axis=1, keepdims=True) / np.sqrt(n_valid) + W[f"{p}.lin_b"]
            logit = logit + z_lin
        return logit.astype(np.float32)

    def _run_track_g(self, x_g: np.ndarray):
        W = self.W
        g_sig = _np_linear(x_g, W["track_g.track_g_proj.weight"], W["track_g.track_g_proj.bias"]).squeeze(-1)
        g_weighted = g_sig * (np.float32(1.0) + np.float32(0.5) * W["causal_score"])[None, :]
        h = _np_gelu(_np_layernorm(_np_linear(g_weighted, W["track_g.track_g_fc1.weight"], W["track_g.track_g_fc1.bias"]), W["track_g.track_g_ln.weight"], W["track_g.track_g_ln.bias"], eps=1e-5))
        h = _np_gelu(_np_linear(h, W["track_g.track_g_fc2.weight"], W["track_g.track_g_fc2.bias"]))
        logit = _np_linear(h, W["track_g.track_g_logit.weight"], W["track_g.track_g_logit.bias"])
        mod_z = _np_linear(h, W["track_g.track_g_mod.weight"], W["track_g.track_g_mod.bias"])
        metab_shift = _np_linear(h, W["track_g.track_g_met.weight"], W["track_g.track_g_met.bias"])
        gene_contrib = g_sig * (W["risk_polarity"] * W["causal_score"])[None, :]
        return logit.astype(np.float32), mod_z.astype(np.float32), metab_shift.astype(np.float32), gene_contrib.astype(np.float32)

    def forward(self, batch: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        W = self.W
        t_mode_i = batch["track_mode"].astype(np.int64)
        x_t = batch["x_track_t"].astype(np.float32)
        m_t = batch["obs_mask_t"].astype(np.float32)
        x_g = batch["x_track_g"].astype(np.float32)
        demo = batch["demo_feats"].astype(np.float32)
        has_demo = batch["has_demo"].astype(np.float32)

        is_t_any = bool((t_mode_i == 0).any())
        is_g_any = bool((t_mode_i == 1).any())

        if is_t_any:
            max_k_all = max(self.member_ks)
            gs, ws, ms = _tokenize_expression_numpy(
                x_t, m_t, causal_score=W["causal_score"], num_steps=max_k_all,
                causal_sel_boost=self.causal_sel_boost, alpha_rank=self.alpha_rank, tanh_div=self.tanh_div,
            )
            stack_raw = np.stack([self._run_member(mi, gs, ws, ms) for mi in range(self.n_members)], axis=0).astype(np.float32)
            if self.use_val_z_align and "member_val_mu" in W and "member_val_sd" in W:
                mu_m = W["member_val_mu"].reshape(-1, 1, 1).astype(np.float32)
                sd_m = np.maximum(W["member_val_sd"].reshape(-1, 1, 1).astype(np.float32), np.float32(1e-6))
                stack_l = (stack_raw - mu_m) / sd_m
                rescale_mu = np.float32(W["member_val_mu"].mean())
                rescale_sd = np.float32(W["member_val_sd"].mean())
            else:
                stack_l = stack_raw
                rescale_mu, rescale_sd = None, None
            M_mem = stack_l.shape[0]
            if M_mem == 1 or self.combiner == "logit":
                logit_t = stack_l.mean(axis=0)
            elif self.combiner == "lse":
                l_c = np.clip(stack_l, np.float32(-14.0), np.float32(14.0))
                b = np.float32(self.lse_beta)
                sc = b * l_c
                smax = sc.max(axis=0, keepdims=True)
                logit_t = ((smax[0] + np.log(np.exp(sc - smax).mean(axis=0))) / b).astype(np.float32)
            elif self.combiner == "prob":
                p = _np_sigmoid(np.clip(stack_l, np.float32(-14.0), np.float32(14.0))).mean(axis=0)
                p = np.clip(p, np.float32(1e-6), np.float32(1.0 - 1e-6))
                logit_t = np.log(p / (np.float32(1.0) - p)).astype(np.float32)
            elif self.combiner == "prob_pow3":
                p = np.clip(_np_sigmoid(np.clip(stack_l, np.float32(-14.0), np.float32(14.0))), np.float32(1e-6), np.float32(1.0 - 1e-6))
                pm = np.clip(np.power(np.power(p, np.float32(3.0)).mean(axis=0), np.float32(1.0 / 3.0)), np.float32(1e-6), np.float32(1.0 - 1e-6))
                logit_t = np.log(pm / (np.float32(1.0) - pm)).astype(np.float32)
            elif self.combiner == "prob_rms":
                p = np.clip(_np_sigmoid(np.clip(stack_l, np.float32(-14.0), np.float32(14.0))), np.float32(1e-6), np.float32(1.0 - 1e-6))
                pm = np.clip(np.sqrt((p * p).mean(axis=0)), np.float32(1e-6), np.float32(1.0 - 1e-6))
                logit_t = np.log(pm / (np.float32(1.0) - pm)).astype(np.float32)
            elif self.combiner == "prob_max":
                logit_t = stack_l.max(axis=0)
            elif self.combiner == "median":
                logit_t = np.median(stack_l, axis=0).astype(np.float32)
            else:
                k = int(M_mem * self.trim_frac)
                if k > 0 and (M_mem - 2 * k) >= 1:
                    logit_t = np.sort(stack_l, axis=0)[k:M_mem - k].mean(axis=0)
                else:
                    logit_t = stack_l.mean(axis=0)
            if rescale_mu is not None:
                logit_t = (rescale_mu + rescale_sd * logit_t).astype(np.float32)

            B = gs.shape[0]
            L_bio = min(self.member_ks[-1], max(1, int(ms.sum(axis=1).max())))
            gb, wb, mb = gs[:, :L_bio], ws[:, :L_bio], ms[:, :L_bio]
            wb_m = wb * mb
            pol_pad = np.concatenate([np.zeros(1, dtype=np.float32), W["risk_polarity"]])
            cs_pad = np.concatenate([np.zeros(1, dtype=np.float32), W["causal_score"]])
            ma_pad_t = np.concatenate([np.zeros((1, W["module_assign"].shape[0]), dtype=np.float32), W["module_assign"].T], axis=0)
            pol_tok = pol_pad[gb]
            cs_tok = cs_pad[gb]
            gc_tok = wb_m * pol_tok * cs_tok
            ma_tok = ma_pad_t[gb]
            mod_num = np.einsum("bk,bkm->bm", gc_tok, ma_tok)
            mod_den = np.sqrt(np.einsum("bk,bkm->bm", (mb * np.abs(pol_tok) * cs_tok) ** 2, ma_tok ** 2) + np.float32(1e-6))
            mod_z_t = (mod_num / mod_den).astype(np.float32)

            gc_full = np.zeros((B, self.n_genes), dtype=np.float32)
            w_full = np.zeros((B, self.n_genes), dtype=np.float32)
            for bi in range(B):
                v_i = gb[bi] > 0
                if np.any(v_i):
                    gc_full[bi, gb[bi, v_i] - 1] = gc_tok[bi, v_i]
                v_all = gs[bi] > 0
                if np.any(v_all):
                    w_full[bi, gs[bi, v_all] - 1] = ws[bi, v_all]
            met_t = np.tanh(np.matmul(w_full, W["w_gm"].T) * np.float32(1.5)).astype(np.float32)

        if is_g_any:
            logit_g, mod_z_g, met_g, gc_g = self._run_track_g(x_g)

        if is_t_any and not is_g_any:
            logit_pure, mod_z, metab_shift, gene_contrib = logit_t, mod_z_t, met_t, gc_full
        elif is_g_any and not is_t_any:
            logit_pure, mod_z, metab_shift, gene_contrib = logit_g, mod_z_g, met_g, gc_g
        else:
            fg = (t_mode_i == 1).astype(np.float32)[:, None]
            logit_pure = (1.0 - fg) * logit_t + fg * logit_g
            mod_z = (1.0 - fg) * mod_z_t + fg * mod_z_g
            metab_shift = (1.0 - fg) * met_t + fg * met_g
            gene_contrib = (1.0 - fg) * gc_full + fg * gc_g

        demo_delta = _np_linear(
            _np_gelu(_np_linear(np.concatenate([demo, logit_pure], axis=-1), W["demo_l1.weight"], W["demo_l1.bias"])),
            W["demo_l2.weight"],
            W["demo_l2.bias"],
        )
        logit_final = logit_pure + has_demo * demo_delta
        return {
            "prob_pure": _np_sigmoid(logit_pure),
            "prob_final": _np_sigmoid(logit_final),
            "mod_z": mod_z,
            "metab_shift": metab_shift,
            "gene_contrib": gene_contrib,
            "logit_pure": logit_pure,
            "logit_final": logit_final,
        }


class GlycoLipidEngine:
    """Singleton wrapper over CG-MetaFormer NumPy-Lite runtime + drug rescue landscape."""

    def __init__(self, gl_dir: Path = GL_DIR, data_dir: Path = GL_DATA_DIR):
        self.gl_dir = Path(gl_dir)
        self.data_dir = Path(data_dir)
        model_path = self.gl_dir / "cg_metaformer_v1_lite.npz"
        prior_dir = self.gl_dir / "priors"
        if not model_path.exists() or not prior_dir.exists():
            raise FileNotFoundError(f"CG-MetaFormer lite assets missing under {self.gl_dir}")

        self.lite = NumpyLiteEngine(model_path)
        self.anchors = pd.read_parquet(prior_dir / "anchor_genes_1600.parquet")
        self.metabolites = pd.read_parquet(prior_dir / "metabolites_96.parquet")
        self.n_genes = len(self.anchors)
        self.sym_to_idx: dict[str, int] = {}
        self.eid_to_idx: dict[str, int] = {}
        for i, (eid, sym) in enumerate(zip(self.anchors["entrez_id"], self.anchors["hgnc_symbol"])):
            self.eid_to_idx[str(eid)] = i
            if pd.notna(sym) and str(sym).strip():
                self.sym_to_idx[str(sym).strip().upper()] = i

        self.tau_bg: dict[str, np.ndarray] = {}
        tau_path = self.gl_dir / "tau_null_glycolipid_600.npz"
        if tau_path.exists():
            t_npz = np.load(tau_path)
            for k in t_npz.files:
                self.tau_bg[k] = np.sort(t_npz[k].astype(np.float32))
            t_npz.close()

        self._tg_ready = False
        self._tg_lookup_rsid: dict[str, list[tuple[int, int, str, str, float]]] = {}
        self._tg_lookup_pos: dict[str, list[tuple[int, int, str, str, float]]] = {}
        self._tg_mean: np.ndarray | None = None
        self._tg_std: np.ndarray | None = None

        self._landscape_df: pd.DataFrame | None = None
        self._stage_leads_df: pd.DataFrame | None = None
        self._metab_heatmap_df: pd.DataFrame | None = None

    def _ensure_track_g(self) -> None:
        if self._tg_ready:
            return
        w_df = pd.read_parquet(self.gl_dir / "track_g_weights.parquet")
        ns = np.load(self.gl_dir / "track_g_norm_stats.npz")
        self._tg_mean = ns["mean"].astype(np.float32)
        self._tg_std = ns["std"].astype(np.float32)
        ns.close()

        for row in w_df.itertuples(index=False):
            gi = int(row.gene_idx)
            rec = (gi, int(row.channel_idx), str(row.effect_allele).upper(), str(row.other_allele).upper(), float(row.weight))
            ch = str(row.chrom).replace("chr", "").strip()
            if pd.notna(row.pos_hg19) and int(row.pos_hg19) > 0:
                self._tg_lookup_pos.setdefault(f"{ch}:{int(row.pos_hg19)}", []).append(rec)
            rs = str(row.rsid).strip()
            if rs.startswith("rs"):
                self._tg_lookup_rsid.setdefault(rs, []).append(rec)
        self._tg_ready = True

    def _format_output(
        self,
        out: dict[str, np.ndarray],
        track_label: str,
        demographics_applied: bool,
        tau_key: str,
        coverage: float,
        extra: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        p_pure = float(out["prob_pure"][0, 0])
        p_fin = float(out["prob_final"][0, 0])
        l_pure = float(out["logit_pure"][0, 0])
        mz = out["mod_z"][0]
        ms = out["metab_shift"][0]
        gc = out["gene_contrib"][0]

        tau = _signed_percentile_tau(l_pure, self.tau_bg.get(tau_key))
        if tau >= 75.0 or p_fin >= 0.70:
            tier = "High_Early_Warning"
        elif tau >= 40.0 or p_fin >= 0.45:
            tier = "Moderate_Watch"
        else:
            tier = "Low_Baseline"

        top_met_idx = np.argsort(-np.abs(ms))[:8]
        met_out = []
        for mi in top_met_idx:
            mrow = self.metabolites.iloc[int(mi)]
            met_out.append({
                "met_id": str(mrow["met_id"]),
                "name": str(mrow["name"]),
                "module": str(mrow["module"]),
                "predicted_z_shift": round(float(ms[mi]), 4),
            })

        top_g_idx = np.argsort(-np.abs(gc))[:10]
        g_out = []
        for gi in top_g_idx:
            if abs(float(gc[gi])) < 1e-6:
                continue
            arow = self.anchors.iloc[int(gi)]
            g_out.append({
                "symbol": str(arow["hgnc_symbol"]),
                "entrez_id": str(arow["entrez_id"]),
                "scorecard_tier": str(arow["scorecard_tier"]),
                "contribution": round(float(gc[gi]), 4),
            })

        mod_dict = {MODULE_KEYS[k]: round(float(mz[k]), 4) for k in range(5)}
        positive_mods = [k for k, v in mod_dict.items() if v > 0.05]
        negative_only = all(v <= 0.0 for v in mod_dict.values())
        if negative_only and p_fin < 0.25:
            pheno = "Non-metabolic / low-metabolic-stress signature (negative pathway Z-scores across all 5 modules)"
        elif tier == "High_Early_Warning":
            pheno = f"Elevated early glycolipid metabolic kidney risk; primary drivers in {', '.join(positive_mods) or 'M1-M5'}"
        elif tier == "Moderate_Watch":
            pheno = f"Borderline/moderate metabolic stress signal ({', '.join(positive_mods) or 'mixed modules'})"
        else:
            pheno = "Low predicted metabolic kidney risk"

        res: dict[str, Any] = {
            "track_used": track_label,
            "runtime_backend": "numpy_lite:cpu",
            "demographics_applied": demographics_applied,
            "scores": {
                "pure_genetic_or_tx_prob": round(p_pure, 5),
                "calibrated_warning_prob": round(p_fin, 5),
                "gl_risk_tau": tau,
                "risk_tier": tier,
            },
            "metabolic_phenotype_verdict": pheno,
            "functional_modules_z": mod_dict,
            "module_labels": MODULE_LABELS,
            "inferred_metabolite_shifts_top8": met_out,
            "top_driving_causal_genes": g_out,
            "confidence_gate": {
                "status": "PASS" if coverage >= 0.015 else "LOW_ANCHOR_COVERAGE_WARNING",
                "anchor_coverage": round(float(coverage), 4),
            },
        }
        if extra:
            res.update(extra)
        return res

    @staticmethod
    def _encode_demographics(demographics: dict[str, Any] | None):
        if not demographics:
            return np.zeros((1, 3), dtype=np.float32), np.zeros((1, 1), dtype=np.float32), False
        has_any = any(demographics.get(k) is not None for k in ("age", "sex", "bmi"))
        if not has_any:
            return np.zeros((1, 3), dtype=np.float32), np.zeros((1, 1), dtype=np.float32), False
        age_v = (float(demographics.get("age") if demographics.get("age") is not None else 50.0) - 50.0) / 15.0
        sex_raw = demographics.get("sex", 0.5)
        sex_str = str(sex_raw).strip().upper()
        sex_v = 1.0 if sex_str in ("M", "MALE", "1", "1.0") else (0.0 if sex_str in ("F", "FEMALE", "0", "0.0") else 0.5)
        bmi_v = (float(demographics.get("bmi") if demographics.get("bmi") is not None else 25.0) - 25.0) / 5.0
        return np.array([[age_v, sex_v, bmi_v]], dtype=np.float32), np.ones((1, 1), dtype=np.float32), True

    def predict_rna(
        self,
        up_genes: Sequence[str] | None = None,
        down_genes: Sequence[str] | None = None,
        expression_map: dict[str, float] | None = None,
        input_format: Literal["deg", "sample_rank", "cohort_z"] = "deg",
        sample_source: Literal["kidney_biopsy", "urine_sediment", "blood_pbmc", "in_vitro"] = "kidney_biopsy",
        demographics: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        if sample_source not in ("kidney_biopsy", "urine_sediment", "blood_pbmc", "in_vitro"):
            raise ValueError(f"Unsupported sample_source: {sample_source}")
        tid = TISSUE_MAP[sample_source]
        x = np.zeros((1, self.n_genes), dtype=np.float32)
        mask = np.zeros((1, self.n_genes), dtype=np.float32)
        hits = 0

        if expression_map:
            vals, idxs = [], []
            for gene_tok, val in expression_map.items():
                if val is None or val != val:
                    continue
                key = str(gene_tok).strip()
                idx = self.sym_to_idx.get(key.upper())
                if idx is None:
                    idx = self.eid_to_idx.get(key)
                if idx is not None:
                    idxs.append(idx)
                    vals.append(float(val))
            if not idxs:
                raise ValueError("No provided genes matched the 1,600 CG-MetaFormer anchor genes.")
            arr = np.asarray(vals, dtype=np.float32)
            if input_format == "sample_rank" and len(arr) > 1:
                arr = np.clip((arr - float(arr.mean())) / float(arr.std() + 1e-6), -5.0, 5.0)
            else:
                arr = np.clip(arr, -5.0, 5.0)
            for idx, v in zip(idxs, arr):
                x[0, idx] = float(v)
                mask[0, idx] = 1.0
            hits = len(set(idxs))
            fmt_label = input_format
        else:
            for g in up_genes or []:
                key = str(g).strip()
                idx = self.sym_to_idx.get(key.upper())
                if idx is None:
                    idx = self.eid_to_idx.get(key)
                if idx is not None:
                    x[0, idx] = 2.0
                    mask[0, idx] = 1.0
                    hits += 1
            for g in down_genes or []:
                key = str(g).strip()
                idx = self.sym_to_idx.get(key.upper())
                if idx is None:
                    idx = self.eid_to_idx.get(key)
                if idx is not None:
                    x[0, idx] = -2.0
                    mask[0, idx] = 1.0
                    hits += 1
            if hits == 0:
                raise ValueError("No up/down genes matched the 1,600 CG-MetaFormer anchor genes.")
            fmt_label = "DEG List"

        demo_arr, has_demo, demo_applied = self._encode_demographics(demographics)
        batch = {
            "track_mode": np.zeros(1, dtype=np.int64),
            "x_track_t": x,
            "obs_mask_t": mask,
            "tissue_id": np.full(1, tid, dtype=np.int64),
            "x_track_g": np.zeros((1, self.n_genes, 6), dtype=np.float32),
            "demo_feats": demo_arr,
            "has_demo": has_demo,
        }
        out = self.lite.forward(batch)
        return self._format_output(
            out,
            f"Track-T ({fmt_label}, {sample_source})",
            demo_applied,
            f"track_t_{sample_source}",
            hits / float(self.n_genes),
            extra={"n_anchor_genes_matched": hits, "sample_source": sample_source},
        )

    def predict_dna(
        self,
        variants_text: str | None = None,
        sample_id: str | None = "HG00403",
        ancestry: Literal["ALL", "AFR", "AMR", "EAS", "EUR", "SAS"] = "EAS",
        demographics: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        self._ensure_track_g()
        x_g = np.zeros((self.n_genes, 6), dtype=np.float32)
        matched_snps = 0
        matched_genes: set[int] = set()

        compl = {"A": "T", "T": "A", "C": "G", "G": "C"}

        def _accum(recs, ref_a: str, alt_a: str, ds_val: float):
            nonlocal matched_snps
            used = False
            for gi, ch_i, ea, oa, w in recs:
                eff_dos = None
                if alt_a == ea and (not oa or ref_a == oa or oa == "*"):
                    eff_dos = ds_val
                elif ref_a == ea and alt_a == oa:
                    eff_dos = 2.0 - ds_val
                elif len(ea) == 1 and len(alt_a) == 1 and ea != compl.get(oa, ""):
                    if compl.get(alt_a) == ea:
                        eff_dos = ds_val
                    elif compl.get(ref_a) == ea:
                        eff_dos = 2.0 - ds_val
                if eff_dos is not None:
                    x_g[gi, ch_i] += float(w) * float(eff_dos)
                    matched_genes.add(gi)
                    used = True
            if used:
                matched_snps += 1

        src_label = sample_id or "Custom Variants"
        if variants_text and variants_text.strip():
            lines = [ln for ln in variants_text.splitlines() if ln.strip()]
            is_vcf = any(ln.startswith("#CHROM") or ln.startswith("##") for ln in lines[:25])
            if is_vcf:
                for line in lines:
                    if line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 10:
                        continue
                    ch = parts[0].replace("chr", "").strip()
                    pos = parts[1].strip()
                    rs = parts[2].split(";")[0].strip()
                    recs = self._tg_lookup_pos.get(f"{ch}:{pos}") or self._tg_lookup_rsid.get(rs)
                    if not recs:
                        continue
                    ref_a = parts[3].upper()
                    alt_a = parts[4].split(",")[0].upper()
                    fmt_keys = parts[8].split(":")
                    smp = parts[9].split(":")
                    ds_val = None
                    if "DS" in fmt_keys and fmt_keys.index("DS") < len(smp):
                        try:
                            ds_val = float(smp[fmt_keys.index("DS")])
                        except ValueError:
                            ds_val = None
                    elif "GT" in fmt_keys and fmt_keys.index("GT") < len(smp):
                        gt_s = smp[fmt_keys.index("GT")]
                        if "." not in gt_s:
                            alleles = gt_s.replace("|", "/").split("/")
                            ds_val = float(sum(1 for a in alleles if a == "1"))
                    if ds_val is not None:
                        _accum(recs, ref_a, alt_a, ds_val)
            else:
                sep = "\t" if "\t" in lines[0] else ","
                df_in = pd.read_csv(io.StringIO(variants_text), sep=sep)
                for row in df_in.itertuples(index=False):
                    rs = str(getattr(row, "rsid", "") or "").strip()
                    ch = str(getattr(row, "chrom", getattr(row, "chr", "")) or "").replace("chr", "").strip()
                    pos = getattr(row, "pos_hg19", getattr(row, "pos", 0))
                    recs = self._tg_lookup_rsid.get(rs) or self._tg_lookup_pos.get(f"{ch}:{pos}")
                    if not recs:
                        continue
                    eff_in = str(getattr(row, "effect_allele", getattr(row, "allele", "")) or "").upper()
                    oth_in = str(getattr(row, "other_allele", "") or "").upper()
                    ds_val = float(getattr(row, "dosage", 0.0))
                    _accum(recs, oth_in, eff_in, ds_val)
        else:
            demo_tsv = self.gl_dir / "sample_hg00403_variants.tsv"
            if not demo_tsv.exists():
                raise FileNotFoundError("Sample HG00403 variant TSV missing.")
            src_label = "HG00403 (1000G EAS)"
            df_in = pd.read_csv(demo_tsv, sep="\t")
            for row in df_in.itertuples(index=False):
                rs = str(row.rsid).split(";")[0].strip()
                ch = str(row.chrom).replace("chr", "").strip()
                pos = int(row.pos_hg19)
                recs = self._tg_lookup_pos.get(f"{ch}:{pos}") or self._tg_lookup_rsid.get(rs)
                if not recs:
                    continue
                _accum(recs, str(row.other_allele).upper(), str(row.effect_allele).upper(), float(row.dosage))

        if matched_snps == 0:
            raise ValueError("No germline variants matched the GRCh37/hg19 cis-eQTL/PGS anchor coordinates.")

        x_g_norm = np.clip((x_g[None, :, :] - self._tg_mean[None, :, :]) / (self._tg_std[None, :, :] + 1e-4), -4.0, 4.0).astype(np.float32)
        demo_arr, has_demo, demo_applied = self._encode_demographics(demographics)
        batch = {
            "track_mode": np.ones(1, dtype=np.int64),
            "x_track_t": np.zeros((1, self.n_genes), dtype=np.float32),
            "obs_mask_t": np.ones((1, self.n_genes), dtype=np.float32),
            "tissue_id": np.full(1, TISSUE_MAP["germline_dna"], dtype=np.int64),
            "x_track_g": x_g_norm,
            "demo_feats": demo_arr,
            "has_demo": has_demo,
        }
        out = self.lite.forward(batch)
        tau_key = f"track_g_{ancestry}" if f"track_g_{ancestry}" in self.tau_bg else "track_g_ALL"
        return self._format_output(
            out,
            f"Track-G (Germline DNA, {ancestry})",
            demo_applied,
            tau_key,
            len(matched_genes) / float(self.n_genes),
            extra={
                "sample_id": src_label,
                "ancestry": ancestry,
                "n_variants_matched": int(matched_snps),
                "n_anchor_genes_with_dna": int(len(matched_genes)),
            },
        )

    def _landscape(self) -> pd.DataFrame:
        if self._landscape_df is None:
            p = self.data_dir / "panel_c_rtps_cf_landscape.csv"
            df = pd.read_csv(p)
            store = get_store()
            cp = store.compounds[~store.compounds.index.duplicated(keep="first")]
            for col in ("clinical_phase", "moa", "tdiki_tier", "tdiki_prob", "diril_label"):
                if col not in df.columns and col in cp.columns:
                    df[col] = df["pert_id"].map(cp[col])
            self._landscape_df = df
        return self._landscape_df

    def _stage_leads(self) -> pd.DataFrame:
        if self._stage_leads_df is None:
            p = self.data_dir / "panel_e_stage_matched_leads.csv"
            self._stage_leads_df = pd.read_csv(p)
        return self._stage_leads_df

    def _metab_heatmap(self) -> pd.DataFrame:
        if self._metab_heatmap_df is None:
            p = self.data_dir / "supp_s2_metab96_drug_heatmap.csv"
            self._metab_heatmap_df = pd.read_csv(p)
        return self._metab_heatmap_df

    def screen_dual_benefit_rescue(
        self,
        stage: str | None = None,
        focus_module: str | None = None,
        min_rtps: float = 20.0,
        min_risk_reduction: float = 0.15,
        max_tdiki_tier: str = "Moderate",
        approved_only: bool = False,
        exclude_diril: bool = True,
        top_k: int = 20,
    ) -> dict[str, Any]:
        df = self._landscape().copy()
        total_pool = len(df)
        if approved_only:
            ph = df["clinical_phase"].fillna("").str.lower()
            df = df[ph.str.contains("approved|launched", regex=True)]
        if exclude_diril and "diril_label" in df.columns:
            df = df[~(df["diril_label"] == 1)]
        if max_tdiki_tier:
            allowed = {"Low"} if str(max_tdiki_tier).lower() == "low" else {"Low", "Moderate"}
            df = df[df["tdiki_tier"].isin(allowed)]

        df = df[(df["rtps"] >= float(min_rtps)) & (df["risk_reduction"] >= float(min_risk_reduction))]

        mod_col_map = {
            "M1": "d_M1", "M1_HEPATORENAL_LIPID_IR": "d_M1",
            "M2": "d_M2", "M2_TUBULAR_FAO_ORGACID": "d_M2", "FAO": "d_M2",
            "M3": "d_M3", "M3_URATE_PURINE_ENDO": "d_M3",
            "M4": "d_M4", "M4_AA_DETOX_REDOX": "d_M4",
            "M5": "d_M5", "M5_LIPOTOXICITY_FIBROSIS": "d_M5", "FIBROSIS": "d_M5",
        }
        mod_col = mod_col_map.get(str(focus_module or "").strip().upper())
        if mod_col and mod_col in df.columns:
            df = df[df[mod_col] < -0.05]
            df = df.assign(
                joint_score=df["rtps"] * 0.45 + df["risk_reduction"] * 25.0 + (-df[mod_col]) * 30.0
            ).sort_values("joint_score", ascending=False)
        else:
            df = df.assign(
                joint_score=df["rtps"] * 0.55 + df["risk_reduction"] * 25.0
            ).sort_values("joint_score", ascending=False)

        def _s(v: Any, default: str = "—") -> str:
            if v is None or pd.isna(v):
                return default
            txt = str(v).strip()
            return txt if txt and txt.lower() != "nan" else default

        def _f(v: Any, nd: int = 3) -> float | None:
            if v is None or pd.isna(v):
                return None
            val = float(v)
            return round(val, nd) if np.isfinite(val) else None

        top_df = df.head(max(1, min(50, int(top_k))))
        records = []
        for idx, row in enumerate(top_df.to_dict("records"), 1):
            records.append({
                "rank": idx,
                "pert_id": _s(row["pert_id"], ""),
                "pert_iname": _s(row["pert_iname"], _s(row["pert_id"], "Unknown")),
                "moa": _s(row.get("moa_short"), _s(row.get("moa"), "—")),
                "clinical_phase": _s(row.get("clinical_phase"), "—"),
                "rtps": _f(row["rtps"], 2),
                "renalconn": _f(row["renalconn"], 2),
                "risk_reduction": _f(row["risk_reduction"], 3),
                "d_M1": _f(row["d_M1"], 3),
                "d_M2": _f(row["d_M2"], 3),
                "d_M3": _f(row["d_M3"], 3),
                "d_M4": _f(row["d_M4"], 3),
                "d_M5": _f(row["d_M5"], 3),
                "tdiki_prob": _f(row.get("tdiki_prob"), 3),
                "tdiki_tier": _s(row.get("tdiki_tier"), "NA"),
                "diril_label": int(row["diril_label"]) if pd.notna(row.get("diril_label")) else None,
                "quadrant": _s(row.get("quadrant"), "—"),
                "joint_score": _f(row["joint_score"], 2),
            })

        stage_df = self._stage_leads()
        if stage:
            sub = stage_df[stage_df["stage"].str.contains(stage, case=False, na=False)]
            if not sub.empty:
                stage_df = sub
        stage_leads = [
            {
                "stage": _s(r.get("stage")).replace("\n", " "),
                "compound": _s(r.get("compound")),
                "moa": _s(r.get("moa_short")),
                "rtps": _f(r.get("rtps"), 2),
                "risk_reduction": _f(r.get("risk_reduction"), 3),
                "d_M2": _f(r.get("d_M2"), 3),
                "d_M5": _f(r.get("d_M5"), 3),
                "tdiki_tier": _s(r.get("tdiki_tier"), "NA"),
                "is_dual_rescue": bool(r["is_dual_rescue"]) if pd.notna(r.get("is_dual_rescue")) else False,
            }
            for r in stage_df.to_dict("records")[:12]
        ]

        return {
            "total_renal_active_pool": total_pool,
            "n_passing_dual_gate": int(len(df)),
            "filters": {
                "stage": stage,
                "focus_module": focus_module,
                "min_rtps": min_rtps,
                "min_risk_reduction": min_risk_reduction,
                "max_tdiki_tier": max_tdiki_tier,
                "approved_only": approved_only,
                "exclude_diril": exclude_diril,
            },
            "results": records,
            "stage_matched_benchmarks": stage_leads,
        }

    def profile_compounds_metabolic_rescue(self, tokens: Sequence[str]) -> dict[str, Any]:
        df = self._landscape()
        hm = self._metab_heatmap()
        store = get_store()
        found = []
        missing = []

        for tok in tokens:
            t = str(tok or "").strip()
            if not t:
                continue
            comp = store.find_compound(t)
            pid = comp["pert_id"] if comp is not None else t
            sub = df[df["pert_id"] == pid]
            if sub.empty:
                sub = df[df["name_lower"] == t.lower()]
            if sub.empty:
                missing.append(t)
                continue
            r = sub.iloc[0]
            cname = str(r["pert_iname"])
            hm_sub = hm[hm["drug"].str.lower() == cname.lower()].copy()
            top_mets = []
            if not hm_sub.empty:
                hm_sub["abs_d"] = hm_sub["d_metab"].abs()
                for mr in hm_sub.sort_values("abs_d", ascending=False).head(6).to_dict("records"):
                    top_mets.append({
                        "met_id": mr["met_id"],
                        "label": mr["met_label"],
                        "module": mr["module"],
                        "d_metab": round(float(mr["d_metab"]), 4),
                    })
            found.append({
                "pert_id": str(r["pert_id"]),
                "pert_iname": cname,
                "moa": "—" if pd.isna(r.get("moa_short")) and pd.isna(r.get("moa")) else str(r.get("moa_short") if pd.notna(r.get("moa_short")) else r.get("moa")),
                "clinical_phase": "—" if pd.isna(r.get("clinical_phase")) else str(r.get("clinical_phase")),
                "rtps": round(float(r["rtps"]), 2) if pd.notna(r.get("rtps")) else None,
                "risk_reduction": round(float(r["risk_reduction"]), 3) if pd.notna(r.get("risk_reduction")) else None,
                "d_M1": round(float(r["d_M1"]), 3) if pd.notna(r.get("d_M1")) else None,
                "d_M2": round(float(r["d_M2"]), 3) if pd.notna(r.get("d_M2")) else None,
                "d_M3": round(float(r["d_M3"]), 3) if pd.notna(r.get("d_M3")) else None,
                "d_M4": round(float(r["d_M4"]), 3) if pd.notna(r.get("d_M4")) else None,
                "d_M5": round(float(r["d_M5"]), 3) if pd.notna(r.get("d_M5")) else None,
                "tdiki_prob": round(float(r["tdiki_prob"]), 3) if pd.notna(r.get("tdiki_prob")) else None,
                "tdiki_tier": "NA" if pd.isna(r.get("tdiki_tier")) else str(r.get("tdiki_tier")),
                "quadrant": None if pd.isna(r.get("quadrant")) else str(r.get("quadrant")),
                "top_metabolite_shifts": top_mets,
            })
        return {"compounds": found, "missing": missing}

    def get_benchmarks(self) -> dict[str, Any]:
        import math
        def _read(name: str):
            p = self.data_dir / name
            if not p.exists():
                return []
            rows = pd.read_csv(p).to_dict("records")
            return [
                {
                    k: (None if (v is None or (isinstance(v, float) and not math.isfinite(v)) or pd.isna(v)) else v)
                    for k, v in r.items()
                }
                for r in rows
            ]

        return {
            "cohort_benchmark": _read("panel_a_cohort_benchmark.csv"),
            "module_progression": _read("panel_b_module_progression.csv"),
            "causal_drivers": _read("panel_b_causal_drivers_metab.csv"),
            "landscape_stats": _read("panel_c_stats.csv"),
            "stage_matched_leads": [
                {**r, "stage": str(r["stage"]).replace("\n", " ")}
                for r in _read("panel_e_stage_matched_leads.csv")
            ],
            "drug_archetypes": _read("panel_d_drug_archetypes.csv"),
            "moa_atlas": _read("supp_s2_moa_cf_atlas.csv"),
            "runtime_parity": _read("supp_s1_runtime_parity.csv"),
            "demo_audit": _read("supp_s2_demo_audit.csv"),
            "heritable_genes": _read("supp_s2_heritable_genes.csv"),
        }


def get_glycolipid_engine() -> GlycoLipidEngine:
    global _ENGINE_CACHE
    if _ENGINE_CACHE is None:
        with _LOCK:
            if _ENGINE_CACHE is None:
                _ENGINE_CACHE = GlycoLipidEngine()
    return _ENGINE_CACHE
