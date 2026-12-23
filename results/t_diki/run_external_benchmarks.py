#!/usr/bin/env python
"""Deterministic 5-fold InChIKey-14 GroupKFold OOF evaluation for external GNN/ADMET tools.

Runs in the `nephro_admet` environment (Chemprop 2.2.4 + ADMET-AI 2.0.1 + PyTorch CUDA)
and saves out-of-fold probabilities to `results/t_diki/cache/external_oof_preds.csv`.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from chemprop import data, featurizers, models, nn
from lightning import pytorch as pl
from lightning.pytorch.callbacks import EarlyStopping
from rdkit import Chem
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import GroupKFold, GroupShuffleSplit
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = Path("/public/home/dongb/agent/renalkb")


def run_chemprop_oof(smis: list[str], y: np.ndarray, groups: pd.Series, with_des: bool, early_stop: bool) -> np.ndarray:
    featurizer = featurizers.SimpleMoleculeMolGraphFeaturizer()
    rd_feat = featurizers.V1RDKit2DNormalizedFeaturizer() if with_des else None
    all_dps = []
    for smi, lbl in zip(smis, y):
        s_use = smi if (smi and Chem.MolFromSmiles(smi) is not None) else "C"
        if rd_feat is not None:
            mol = Chem.MolFromSmiles(s_use)
            x_d = rd_feat(mol) if mol is not None else np.zeros(200, dtype=np.float32)
            x_d = np.nan_to_num(x_d, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)
            all_dps.append(data.MoleculeDatapoint.from_smi(s_use, [float(lbl)], x_d=x_d))
        else:
            all_dps.append(data.MoleculeDatapoint.from_smi(s_use, [float(lbl)]))

    oof = np.zeros(len(y), dtype=np.float64)
    for fold, (tr_all, te) in enumerate(GroupKFold(n_splits=5).split(smis, y, groups)):
        pl.seed_everything(20261119 + fold, workers=True)
        if early_stop:
            gss = GroupShuffleSplit(n_splits=1, test_size=0.15, random_state=20261119 + fold)
            tr_sub, val_sub = next(gss.split(tr_all, y[tr_all], groups.iloc[tr_all]))
            tr_idx, val_idx = tr_all[tr_sub], tr_all[val_sub]
        else:
            tr_idx, val_idx = tr_all, None

        tr_dset = data.MoleculeDataset([all_dps[i] for i in tr_idx], featurizer)
        te_dset = data.MoleculeDataset([all_dps[i] for i in te], featurizer)
        val_dset = data.MoleculeDataset([all_dps[i] for i in val_idx], featurizer) if val_idx is not None else None
        d_xd = tr_dset.d_xd if with_des else 0
        if with_des:
            xd_scaler = tr_dset.normalize_inputs("X_d")
            if val_dset is not None:
                val_dset.normalize_inputs("X_d", xd_scaler)
            te_dset.normalize_inputs("X_d", xd_scaler)
            xd_tf = nn.ScaleTransform.from_standard_scaler(xd_scaler)
        else:
            xd_tf = None

        tr_loader = data.build_dataloader(tr_dset, batch_size=32, shuffle=True, num_workers=0)
        te_loader = data.build_dataloader(te_dset, batch_size=64, shuffle=False, num_workers=0)
        val_loader = data.build_dataloader(val_dset, batch_size=64, shuffle=False, num_workers=0) if val_dset is not None else None

        if early_stop:
            mp = nn.BondMessagePassing(dropout=0.2)
            agg = nn.MeanAggregation()
            ffn = nn.BinaryClassificationFFN(input_dim=mp.output_dim + d_xd, hidden_dim=200, n_layers=1, dropout=0.3)
            mpnn = models.MPNN(mp, agg, ffn, batch_norm=True, init_lr=5e-4, max_lr=1e-3, final_lr=1e-4, X_d_transform=xd_tf)
            callbacks = [EarlyStopping(monitor="val_loss", patience=6, mode="min")]
            max_ep = 30
        else:
            mp = nn.BondMessagePassing()
            agg = nn.MeanAggregation()
            ffn = nn.BinaryClassificationFFN(input_dim=mp.output_dim + d_xd, hidden_dim=300, n_layers=2, dropout=0.2)
            mpnn = models.MPNN(mp, agg, ffn, batch_norm=True, X_d_transform=xd_tf)
            callbacks = []
            max_ep = 25

        trainer = pl.Trainer(
            logger=False, enable_checkpointing=False, enable_progress_bar=False,
            callbacks=callbacks, accelerator="gpu" if torch.cuda.is_available() else "cpu",
            devices=1, max_epochs=max_ep,
        )
        trainer.fit(mpnn, tr_loader, val_loader)
        preds = trainer.predict(mpnn, te_loader)
        oof[te] = torch.cat(preds, dim=0).squeeze(-1).cpu().numpy()
    return oof


def main() -> None:
    pl.seed_everything(20261119, workers=True)
    torch.set_float32_matmul_precision("medium")

    cache_dir = ROOT / "results" / "t_diki" / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    meta = pd.read_csv(cache_dir / "lincs_diril_395_meta.csv")
    meta["smiles_use"] = meta["smiles_use"].fillna("").astype(str)
    groups = meta["inchikey14"].astype("string").fillna("")
    groups = groups.where(groups.str.len() > 4, meta["pert_id"].astype("string")).astype(str)
    smis = meta["smiles_use"].tolist()
    y = meta["diril_label"].to_numpy()
    vc = groups.value_counts()
    weights = 1.0 / groups.map(vc).to_numpy(dtype=np.float64)
    weights /= weights.mean()

    valid_idx = [i for i, s in enumerate(smis) if s and Chem.MolFromSmiles(s) is not None]
    admet_model = ADMETModel()
    preds_valid = admet_model.predict(smiles=[smis[i] for i in valid_idx])
    raw_cols = [c for c in preds_valid.columns if not c.endswith("_drugbank_approved_percentile")]
    preds_df = pd.DataFrame(0.5, index=range(len(smis)), columns=raw_cols)
    preds_df.iloc[valid_idx] = preds_valid[raw_cols].to_numpy()
    mpnn41_cols = raw_cols[11:] if len(raw_cols) == 52 else raw_cols

    oof_admet_41 = np.zeros(len(y))
    oof_admet_52 = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=5).split(preds_df, y, groups):
        m41 = Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000, random_state=0))])
        m41.fit(preds_df[mpnn41_cols].iloc[tr], y[tr], clf__sample_weight=weights[tr])
        oof_admet_41[te] = m41.predict_proba(preds_df[mpnn41_cols].iloc[te])[:, 1]

        m52 = Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000, random_state=0))])
        m52.fit(preds_df[raw_cols].iloc[tr], y[tr], clf__sample_weight=weights[tr])
        oof_admet_52[te] = m52.predict_proba(preds_df[raw_cols].iloc[te])[:, 1]

    oof_dmpnn = run_chemprop_oof(smis, y, groups, with_des=False, early_stop=False)
    oof_dmpnn_des = run_chemprop_oof(smis, y, groups, with_des=True, early_stop=True)

    out_df = pd.DataFrame({
        "pert_id": meta["pert_id"],
        "diril_label": y,
        "admet_ai_dili_zs": preds_df["DILI"].to_numpy(),
        "admet_ai_clintox_zs": preds_df["ClinTox"].to_numpy(),
        "admet_ai_41mpnn_oof": oof_admet_41,
        "admet_ai_52all_oof": oof_admet_52,
        "chemprop_dmpnn_oof": oof_dmpnn,
        "chemprop_dmpnn_des_oof": oof_dmpnn_des,
    })
    out_df.to_csv(cache_dir / "external_oof_preds.csv", index=False)

    for col in out_df.columns[2:]:
        p = out_df[col].to_numpy()
        print(f"  {col:24s}: AUROC={roc_auc_score(y, p):.4f} | AUPRC={average_precision_score(y, p):.4f} | Brier={brier_score_loss(y, p):.4f}")


if __name__ == "__main__":
    main()
