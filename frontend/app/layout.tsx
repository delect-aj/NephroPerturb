import type { Metadata } from "next";
import "./globals.css";
import Nav from "@/components/Nav";
import AgentDrawer from "@/components/AgentDrawer";
import { AgentProvider } from "@/components/AgentContext";

export const metadata: Metadata = {
  title: "RenalKB–NephroAgent · Kidney Drug Discovery & Safety Platform",
  description:
    "Kidney perturbation knowledge base integrating RTPS 2.0, T-DIKI v3 nephrotoxicity, CG-MetaFormer glycolipid rescue, Target CADD & 41-ADMET, and Policy-Gated Agent/MCP orchestration.",
  icons: { icon: "/favicon.svg" },
};

export default function RootLayout({ children }: { children: React.ReactNode }) {
  return (
    <html lang="en">
      <body>
        <AgentProvider>
          <div className="shell">
            <Nav />
            <main className="main">
              <AgentDrawer />
              {children}
            </main>
          </div>
        </AgentProvider>
      </body>
    </html>
  );
}
