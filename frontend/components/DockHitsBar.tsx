"use client";
import { useState } from "react";
import { useRouter } from "next/navigation";

export default function DockHitsBar({
  pertIds,
  sourceLabel,
  defaultTarget = "TGFBR1",
}: {
  pertIds: string[];
  sourceLabel: string;
  defaultTarget?: string;
}) {
  const router = useRouter();
  const [target, setTarget] = useState(defaultTarget);
  const [topK, setTopK] = useState(25);

  if (!pertIds || pertIds.length === 0) return null;

  function launchBridge() {
    const cleanTarget = (target || "TGFBR1").trim().toUpperCase();
    const subset = pertIds.slice(0, topK);
    try {
      window.sessionStorage.setItem(
        "nephro_bridged_hits",
        JSON.stringify({
          pertIds: subset,
          sourceLabel,
          createdAt: Date.now(),
        })
      );
    } catch {
      // fallback via URL param for short lists
    }
    router.push(`/target/?symbol=${encodeURIComponent(cleanTarget)}&from_hits=1`);
  }

  return (
    <div className="row" style={{ gap: 6, flexWrap: "wrap", alignItems: "center" }}>
      <select
        value={topK}
        onChange={(e) => setTopK(Number(e.target.value))}
        style={{ width: "auto", padding: "4px 6px", fontSize: 12 }}
        aria-label="Top K hits to dock"
      >
        {[10, 25, 50, 100].map((k) => (
          <option key={k} value={k}>
            Top {Math.min(k, pertIds.length)} hits
          </option>
        ))}
      </select>
      <input
        type="text"
        value={target}
        onChange={(e) => setTarget(e.target.value)}
        placeholder="Target (e.g. TGFBR1)"
        style={{ width: 115, padding: "4px 6px", fontSize: 12 }}
        aria-label="Target protein symbol"
      />
      <button type="button" className="ghost mini" onClick={launchBridge}>
        Dock Hits vs Target →
      </button>
    </div>
  );
}
