"use client";
import { useEffect, useState } from "react";
import { apiJson } from "@/lib/api";

export default function DownloadsPage() {
  const [items, setItems] = useState<any[]>([]);
  const [error, setError] = useState("");

  useEffect(() => {
    apiJson("/api/v1/downloads")
      .then((d) => setItems(d.downloads || []))
      .catch((e) => setError(String(e.message || e)));
  }, []);

  return (
    <>
      <div className="page-head">
        <h1>Downloads</h1>
      </div>
      <div className="sub">
        Standardized GMT signature sets with SHA-256 checksums and matrix provenance.
      </div>
      {error && (
        <div
          className="card"
          style={{ marginBottom: 12, color: "var(--bad)", borderColor: "#fca5a5" }}
        >
          Failed to load download manifest: {error}
        </div>
      )}
      <div className="split-aside">
        <div className="card">
          <h2>Release &amp; Pure-Human Attribution</h2>
          <div className="kv">
            <div>Matrix version</div>
            <div>lincs2020-direct-cell (Pure Homo sapiens 9606)</div>
            <div>LINCS sources</div>
            <div>GSE92742 + GSE70138 + LINCS 2020 + ChemPert</div>
            <div>Gene space</div>
            <div>19,528 HGNC human (12,328 L1000 / 10,174 BING)</div>
            <div>Genetics &amp; Networks</div>
            <div>Open Targets v25 + Susztak Kidney Biobank + gnomAD + HumanBase</div>
            <div>Single-Cell Atlases</div>
            <div>KPMP (Nature 2023) + Humphreys DKD + Obstructive Nephropathy</div>
            <div>Open Licenses</div>
            <div className="small">
              HPA v26.0 (CC BY-SA 3.0) · HumanBase / Open Targets / ChEMBL / CZ CELLxGENE (CC BY 4.0) · Broad LINCS / GTEx v10 / ChemPert / Susztak Biobank
            </div>
          </div>
        </div>

        <div className="card">
          <h2>GMT Signature Archives ({items.length})</h2>
          <table>
            <thead>
              <tr>
                <th>File</th>
                <th>Size</th>
                <th>SHA-256</th>
                <th>Link</th>
              </tr>
            </thead>
            <tbody>
              {items.map((f) => (
                <tr key={f.file}>
                  <td className="mono small">{f.file}</td>
                  <td>{(f.bytes / 1e6).toFixed(1)} MB</td>
                  <td className="mono small">{String(f.sha256).slice(0, 20)}…</td>
                  <td>
                    <a href={f.url}>Download</a>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </>
  );
}
