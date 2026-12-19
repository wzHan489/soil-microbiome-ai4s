const COLORS = {
  IW: "#2563eb",
  CW: "#ea580c",
  TW: "#059669",
  Other: "#94a3b8",
  purple: "#7c3aed",
  ink: "#12231c",
  muted: "#5b6f66",
  grid: "#e2e8e2",
};

const GROUP_LABELS = {
  IW: "内陆湿地 IW",
  CW: "滨海湿地 CW",
  TW: "青藏高原湿地 TW",
};

const COMPOSITION_PALETTE = [
  "#0f766e",
  "#ea580c",
  "#2563eb",
  "#7c3aed",
  "#db2777",
  "#ca8a04",
  "#0891b2",
  "#4f46e5",
  "#65a30d",
  "#c2410c",
  "#be123c",
  "#64748b",
];

let dashboardData = null;
let renderedTabs = new Set();

const plotConfig = {
  responsive: true,
  displaylogo: false,
  modeBarButtonsToRemove: ["lasso2d", "select2d"],
};

function baseLayout(extra = {}) {
  return {
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "#ffffff",
    font: {
      family: "Inter, 'Microsoft YaHei', 'Noto Sans SC', sans-serif",
      color: COLORS.ink,
      size: 12,
    },
    margin: { l: 74, r: 42, t: 42, b: 74 },
    hoverlabel: {
      bgcolor: "#0d3529",
      bordercolor: "#0d3529",
      font: { color: "#ffffff" },
    },
    ...extra,
  };
}

function axis(title) {
  return {
    title,
    gridcolor: COLORS.grid,
    zerolinecolor: "#cbd5d1",
    linecolor: "#cbd5d1",
    tickfont: { color: COLORS.muted },
  };
}

async function init() {
  try {
    const response = await fetch("data/dashboard.json");
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    dashboardData = await response.json();
  } catch (error) {
    document.querySelectorAll(".plot").forEach((element) => {
      element.innerHTML =
        '<div class="plot-error">交互数据加载失败。请通过 GitHub Pages 或本地 HTTP 服务打开页面。</div>';
    });
    console.error(error);
    return;
  }

  if (!window.Plotly) {
    document.querySelectorAll(".plot").forEach((element) => {
      element.innerHTML =
        '<div class="plot-error">Plotly 脚本未加载；可继续查看下方静态 SVG 图。</div>';
    });
    return;
  }

  initTabs();
  initPcoaControls();
  initAlphaControls();
  initCompositionControls();
  initTaxaTable();

  renderPcoa();
  renderedTabs.add("pcoa");
}

function initTabs() {
  const buttons = document.querySelectorAll(".tab-button");
  const panels = document.querySelectorAll(".tab-panel");

  buttons.forEach((button) => {
    button.addEventListener("click", () => {
      const target = button.dataset.tab;
      buttons.forEach((item) => item.classList.toggle("active", item === button));
      panels.forEach((panel) =>
        panel.classList.toggle("active", panel.dataset.panel === target),
      );

      if (!renderedTabs.has(target)) {
        renderTab(target);
        renderedTabs.add(target);
      }

      window.setTimeout(() => {
        const element = document.querySelector(`[data-panel="${target}"] .js-plotly-plot`);
        if (element && window.Plotly) window.Plotly.Plots.resize(element);
      }, 80);
    });
  });
}

function renderTab(tab) {
  if (tab === "alpha") renderAlpha();
  if (tab === "composition") renderComposition();
  if (tab === "mantel") renderMantel();
  if (tab === "taxa") renderTaxaTable();
}

function initPcoaControls() {
  const checks = document.getElementById("pcoaGroupChecks");
  dashboardData.group_order.forEach((group) => {
    const label = document.createElement("label");
    label.className = "group-check";
    label.innerHTML = `<input type="checkbox" value="${group}" checked />${GROUP_LABELS[group] || group}`;
    checks.appendChild(label);
  });

  checks.addEventListener("change", renderPcoa);
  document.getElementById("pcoaColor").addEventListener("change", renderPcoa);
}

function renderPcoa() {
  const selectedGroups = new Set(
    [...document.querySelectorAll("#pcoaGroupChecks input:checked")].map(
      (input) => input.value,
    ),
  );
  const colorVariable = document.getElementById("pcoaColor").value;
  const points = dashboardData.samples.filter((row) => selectedGroups.has(row.Group));
  const customdata = points.map((row) => [
    row.SampleID,
    GROUP_LABELS[row.Group] || row.Group,
    row.Salinity,
    row.Type,
    row.Observed,
    Number(row.Shannon).toFixed(3),
    Number(row.Conductivity).toFixed(1),
    Number(row.pH).toFixed(2),
    Number(row.Temperature).toFixed(1),
  ]);
  const hovertemplate =
    "<b>%{customdata[0]}</b><br>" +
    "%{customdata[1]} · %{customdata[2]}<br>" +
    "区域 Type: %{customdata[3]}<br>" +
    "Observed: %{customdata[4]} · Shannon: %{customdata[5]}<br>" +
    "Conductivity: %{customdata[6]} · pH: %{customdata[7]} · Temp: %{customdata[8]}<extra></extra>";

  let traces;
  let colorbar = {};
  if (colorVariable === "Group") {
    traces = dashboardData.group_order
      .filter((group) => selectedGroups.has(group))
      .map((group) => {
        const groupRows = points.filter((row) => row.Group === group);
        const indices = points
          .map((row, index) => (row.Group === group ? index : -1))
          .filter((index) => index >= 0);
        return {
          type: "scatter",
          mode: "markers",
          name: GROUP_LABELS[group] || group,
          x: groupRows.map((row) => row.PCoA1),
          y: groupRows.map((row) => row.PCoA2),
          customdata: indices.map((index) => customdata[index]),
          hovertemplate,
          marker: {
            size: 10,
            color: COLORS[group],
            line: { color: "#ffffff", width: 1 },
            opacity: 0.9,
          },
        };
      });
  } else {
    const values = points.map((row) => Number(row[colorVariable]));
    traces = [
      {
        type: "scatter",
        mode: "markers",
        name: colorVariable,
        x: points.map((row) => row.PCoA1),
        y: points.map((row) => row.PCoA2),
        customdata,
        hovertemplate,
        marker: {
          size: 11,
          color: values,
          colorscale: [
            [0, "#dbeafe"],
            [0.35, "#38bdf8"],
            [0.68, "#7c3aed"],
            [1, "#f97316"],
          ],
          colorbar: {
            title: { text: colorVariable, side: "right" },
            thickness: 12,
            len: 0.62,
          },
          line: { color: "#ffffff", width: 0.8 },
          opacity: 0.92,
        },
      },
    ];
    colorbar = { showlegend: false };
  }

  const axisOne = Number(dashboardData.samples[0].explained_axis1 * 100).toFixed(1);
  const axisTwo = Number(dashboardData.samples[0].explained_axis2 * 100).toFixed(1);
  const layout = baseLayout({
    ...colorbar,
    xaxis: axis(`PCoA1 (${axisOne}%)`),
    yaxis: axis(`PCoA2 (${axisTwo}%)`),
    legend: {
      orientation: "h",
      x: 0,
      y: 1.08,
      bgcolor: "rgba(255,255,255,0.7)",
    },
    shapes: [
      {
        type: "line",
        x0: 0,
        x1: 0,
        y0: Math.min(...points.map((row) => row.PCoA2)),
        y1: Math.max(...points.map((row) => row.PCoA2)),
        line: { color: "#94a3b8", width: 1, dash: "dot" },
      },
      {
        type: "line",
        y0: 0,
        y1: 0,
        x0: Math.min(...points.map((row) => row.PCoA1)),
        x1: Math.max(...points.map((row) => row.PCoA1)),
        line: { color: "#94a3b8", width: 1, dash: "dot" },
      },
    ],
  });
  Plotly.react("pcoaPlot", traces, layout, plotConfig);
}

function initAlphaControls() {
  document.getElementById("alphaMetric").addEventListener("change", renderAlpha);
}

function renderAlpha() {
  const metric = document.getElementById("alphaMetric").value;
  const test = dashboardData.alpha_tests.find((row) => row.metric === metric);
  const statChip = document.getElementById("alphaStat");
  statChip.textContent =
    `Kruskal-Wallis H = ${Number(test.statistic).toFixed(2)} · ` +
    `p = ${formatP(test.p_value)} · FDR = ${formatP(test.fdr)}`;

  const traces = dashboardData.group_order.map((group) => ({
    type: "box",
    name: GROUP_LABELS[group] || group,
    y: dashboardData.samples
      .filter((row) => row.Group === group)
      .map((row) => row[metric]),
    boxpoints: "all",
    jitter: 0.28,
    pointpos: 0,
    whiskerwidth: 0.5,
    width: 0.52,
    fillcolor: hexToRgba(COLORS[group], 0.18),
    line: { color: COLORS[group], width: 2 },
    marker: {
      color: COLORS[group],
      size: 5.5,
      opacity: 0.72,
      line: { color: "#ffffff", width: 0.5 },
    },
    hovertemplate: `${GROUP_LABELS[group]}<br>${metric}: %{y:.3f}<extra></extra>`,
  }));

  const yTitle = metric === "Observed" ? "Observed richness" : metric;
  Plotly.newPlot("alphaPlot", traces, baseLayout({ yaxis: axis(yTitle), showlegend: false }), plotConfig);
}

function initCompositionControls() {
  document.getElementById("compositionLevel").addEventListener("change", renderComposition);
}

function renderComposition() {
  const level = document.getElementById("compositionLevel").value;
  const rows =
    level === "phylum"
      ? dashboardData.composition_phylum
      : dashboardData.composition_genus;
  const groupOrder = dashboardData.group_order;
  const taxa = [];
  rows.forEach((row) => {
    if (!taxa.includes(row.taxon)) taxa.push(row.taxon);
  });

  const traces = taxa.map((taxon, index) => {
    const values = groupOrder.map((group) => {
      const row = rows.find(
        (item) => item.group === group && item.taxon === taxon,
      );
      return row ? row.mean_proportion * 100 : 0;
    });
    return {
      type: "bar",
      name: taxon,
      x: groupOrder.map((group) => GROUP_LABELS[group] || group),
      y: values,
      marker: {
        color:
          taxon === "Other"
            ? COLORS.Other
            : COMPOSITION_PALETTE[index % COMPOSITION_PALETTE.length],
        line: { color: "#ffffff", width: 0.6 },
      },
      hovertemplate: `${taxon}<br>%{x}<br>%{y:.2f}%<extra></extra>`,
    };
  });

  Plotly.newPlot(
    "compositionPlot",
    traces,
    baseLayout({
      barmode: "stack",
      yaxis: axis("Mean relative abundance (%)"),
      xaxis: { tickfont: { color: COLORS.muted } },
      legend: {
        orientation: "v",
        x: 1.02,
        y: 1,
        bgcolor: "rgba(255,255,255,0.72)",
      },
      margin: { l: 74, r: 190, t: 32, b: 78 },
    }),
    plotConfig,
  );
}

function renderMantel() {
  const rows = [...dashboardData.mantel].sort((a, b) => a.mantel_r - b.mantel_r);
  const trace = {
    type: "bar",
    orientation: "h",
    x: rows.map((row) => row.mantel_r),
    y: rows.map((row) => row.variable),
    marker: {
      color: rows.map((row) => (row.fdr < 0.05 ? COLORS.purple : COLORS.Other)),
    },
    customdata: rows.map((row) => [row.p_value, row.fdr]),
    text: rows.map((row) => Number(row.mantel_r).toFixed(2)),
    textposition: "outside",
    cliponaxis: false,
    hovertemplate:
      "<b>%{y}</b><br>Mantel r = %{x:.3f}<br>p = %{customdata[0]:.3g}<br>FDR = %{customdata[1]:.3g}<extra></extra>",
  };
  Plotly.newPlot(
    "mantelPlot",
    [trace],
    baseLayout({
      xaxis: axis("Mantel r（Bray-Curtis 群落距离 vs 环境欧氏距离）"),
      yaxis: { tickfont: { color: COLORS.muted } },
      margin: { l: 110, r: 54, t: 32, b: 78 },
    }),
    plotConfig,
  );
}

function initTaxaTable() {
  document.getElementById("taxaLevel").addEventListener("change", renderTaxaTable);
  document.getElementById("taxaSearch").addEventListener("input", renderTaxaTable);
  renderTaxaTable();
}

function renderTaxaTable() {
  const level = document.getElementById("taxaLevel").value;
  const query = document.getElementById("taxaSearch").value.trim().toLowerCase();
  const source =
    level === "genus"
      ? dashboardData.differential_genus
      : dashboardData.differential_phylum;
  const rows = source
    .filter((row) => row.taxon.toLowerCase().includes(query))
    .sort((a, b) => a.fdr - b.fdr || b.effect_range - a.effect_range)
    .slice(0, 40);

  const tbody = document.querySelector("#taxaTable tbody");
  tbody.innerHTML = rows
    .map(
      (row) => `
        <tr>
          <td><strong>${escapeHtml(row.taxon)}</strong></td>
          <td><span class="group-pill ${row.enriched_group}">${row.enriched_group}</span></td>
          <td>${(row.effect_range * 100).toFixed(2)} pp</td>
          <td>${(row.mean_proportion * 100).toFixed(2)}%</td>
          <td>${Number(row.statistic).toFixed(1)}</td>
          <td>${formatP(row.fdr)} ${stars(row.fdr)}</td>
        </tr>`,
    )
    .join("");

  const significant = source.filter((row) => row.fdr < 0.05).length;
  document.getElementById("taxaCount").textContent =
    `FDR < 0.05：${significant} / ${source.length}` + (rows.length === 40 ? " · 仅显示前 40 行" : "");
}

function formatP(value) {
  const number = Number(value);
  if (!Number.isFinite(number)) return "—";
  if (number < 0.001) return number.toExponential(2);
  return number.toFixed(number < 0.01 ? 4 : 3);
}

function stars(fdr) {
  if (fdr < 0.001) return "***";
  if (fdr < 0.01) return "**";
  if (fdr < 0.05) return "*";
  return "";
}

function hexToRgba(hex, alpha) {
  const value = hex.replace("#", "");
  const r = parseInt(value.slice(0, 2), 16);
  const g = parseInt(value.slice(2, 4), 16);
  const b = parseInt(value.slice(4, 6), 16);
  return `rgba(${r}, ${g}, ${b}, ${alpha})`;
}

function escapeHtml(value) {
  return String(value)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;")
    .replaceAll("'", "&#039;");
}

document.addEventListener("DOMContentLoaded", init);
