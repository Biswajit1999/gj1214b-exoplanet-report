"use strict";

async function loadPhaseAudit() {
  const response = await fetch("research/phase-offset/covariance_sensitivity.csv");
  if (!response.ok) {
    return;
  }
  const [head, ...lines] = (await response.text()).trim().split(/\r?\n/);
  const columns = head.split(",");
  const rows = lines.map(line => Object.fromEntries(
    line.split(",").map((value, index) => [columns[index], Number(value)])
  ));
  if (rows.length !== 124) {
    return;
  }
  const rho = document.getElementById("phase-rho");
  const floor = document.getElementById("phase-floor");
  const output = document.getElementById("phase-result");
  function render() {
    const row = rows.find(item => item.rho_adjacent === Number(rho.value) &&
      item.floor_deg === Number(floor.value));
    if (row) {
      output.textContent = "Additional error " + row.floor_deg + "°. Constant fit " +
        row.constant_offset_deg.toFixed(2) + "°. Conditional χ² = " +
        row.constant_chi2.toFixed(2) + " (13 dof), p = " + row.constant_p.toPrecision(3) + ".";
    }
  }
  rho.addEventListener("change", render);
  floor.addEventListener("input", render);
  render();
  document.getElementById("phase-explorer").hidden = false;
}

loadPhaseAudit().catch(() => {
  // The static report remains available.
});
