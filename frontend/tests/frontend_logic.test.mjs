import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import test from "node:test";
import {
  CONFORMAL_NOTE,
  PROHIBITED_PHRASES,
  SIGN_CONVENTION_NOTE,
  STABILITY_DISCLAIMER,
  containsProhibitedWording,
  formatNumber,
} from "../lib/constants.ts";

test("scientific constants enforce disclaimers and prohibited wording detection", () => {
  assert.ok(STABILITY_DISCLAIMER.includes("Stability is not activity"));
  assert.ok(SIGN_CONVENTION_NOTE.includes("Stabilizing"));
  assert.ok(CONFORMAL_NOTE.includes("M = 19"));

  assert.equal(containsProhibitedWording("Predicted stabilizing by SPURS."), false);
  for (const phrase of PROHIBITED_PHRASES) {
    assert.equal(containsProhibitedWording(`Note: ${phrase}`), true);
  }
});

test("formatNumber handles finite, null, and NaN cleanly", () => {
  assert.equal(formatNumber(-0.69424, 3), "-0.694");
  assert.equal(formatNumber(null, 3), "—");
  assert.equal(formatNumber(undefined, 2), "—");
  assert.equal(formatNumber(Number.NaN, 2), "—");
});

test("frontend UI components never contain unguarded prohibited PRD 9.3 recommendations", () => {
  const uiFiles = [
    path.resolve("app/page.tsx"),
    path.resolve("components/ResultsDashboard.tsx"),
    path.resolve("components/MutationDetailPanel.tsx"),
    path.resolve("components/MolstarViewer.tsx"),
    path.resolve("components/ParetoScatterPlot.tsx"),
  ];
  for (const fp of uiFiles) {
    const content = fs.readFileSync(fp, "utf-8").toLowerCase();
    for (const phrase of PROHIBITED_PHRASES) {
      assert.equal(
        content.includes(phrase),
        false,
        `Found prohibited phrase "${phrase}" in ${path.basename(fp)}`
      );
    }
  }
});
