import type { Metadata } from "next";
import "./globals.css";

export const metadata: Metadata = {
  title: "EnzyStab — Enzyme Stability & Functional Context Intelligence (V1)",
  description:
    "Leakage-controlled enzyme stability prioritization pairing normalized SPURS and ThermoMPNN predictions with cluster conformal intervals, OOD checks, and M-CSA/UniProt/biological-assembly risk annotations.",
};

export default function RootLayout({ children }: { children: React.ReactNode }) {
  return (
    <html lang="en">
      <body>{children}</body>
    </html>
  );
}
