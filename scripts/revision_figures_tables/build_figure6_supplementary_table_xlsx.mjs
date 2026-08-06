import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const root = process.env.RNASEQ_PROJECT_ROOT || process.cwd();
const fig6Dir = path.join(root, "Scirep20260804_revision_RNAseq/results/figure6_revised_12genes");
const outDir = path.join(root, "Scirep20260804_revision_RNAseq/results/supplementary_tables");
const statsFile = path.join(fig6Dir, "Figure6_12gene_edgeR_within_and_interaction_statistics.tsv");
const expressionFile = path.join(fig6Dir, "Figure6h_12gene_expression_plot_data.csv");
const outputFile = path.join(outDir, "Supplementary_Table_Figure6_12gene_within_and_interaction_statistics.xlsx");

const withinContrasts = new Set([
  "WT_HID_vs_ND",
  "Slc5a5KO_HID_vs_ND",
  "Slc26a7KO_HID_vs_ND",
]);

const interactionContrasts = new Set([
  "Interaction_Slc26a7KO_vs_WT_HID_response",
  "Interaction_Slc5a5KO_vs_WT_HID_response",
  "Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response",
]);

const targetGeneOrder = [
  "Duox2",
  "Duoxa2",
  "Iyd",
  "Slc26a4",
  "Slc26a7",
  "Slc5a5",
  "Tg",
  "Tpo",
  "Tshr",
  "Cftr",
  "Clcn5",
  "Ano1",
];

const contrastDisplay = {
  WT_HID_vs_ND: "WT: HID vs ND",
  Slc5a5KO_HID_vs_ND: "Slc5a5KO: HID vs ND",
  Slc26a7KO_HID_vs_ND: "Slc26a7KO: HID vs ND",
  Interaction_Slc26a7KO_vs_WT_HID_response: "(Slc26a7KO HID-ND) - (WT HID-ND)",
  Interaction_Slc5a5KO_vs_WT_HID_response: "(Slc5a5KO HID-ND) - (WT HID-ND)",
  Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response: "(Slc26a7KO HID-ND) - (Slc5a5KO HID-ND)",
};

function parseDelimited(text, delimiter) {
  const rows = [];
  let row = [];
  let field = "";
  let inQuotes = false;
  for (let i = 0; i < text.length; i += 1) {
    const c = text[i];
    const next = text[i + 1];
    if (c === '"') {
      if (inQuotes && next === '"') {
        field += '"';
        i += 1;
      } else {
        inQuotes = !inQuotes;
      }
    } else if (c === delimiter && !inQuotes) {
      row.push(field);
      field = "";
    } else if ((c === "\n" || c === "\r") && !inQuotes) {
      if (c === "\r" && next === "\n") i += 1;
      row.push(field);
      if (row.some((v) => v !== "")) rows.push(row);
      row = [];
      field = "";
    } else {
      field += c;
    }
  }
  row.push(field);
  if (row.some((v) => v !== "")) rows.push(row);
  return rows;
}

function rowsToObjects(rows) {
  const [headers, ...body] = rows;
  return body.map((r) => Object.fromEntries(headers.map((h, i) => [h, r[i] ?? ""])));
}

function asNumber(value) {
  const n = Number(value);
  return Number.isFinite(n) ? n : null;
}

function asBoolean(value) {
  return String(value).toUpperCase() === "TRUE";
}

function direction(logFC) {
  if (logFC === null) return "";
  if (logFC > 0) return "Higher in HID / positive interaction";
  if (logFC < 0) return "Lower in HID / negative interaction";
  return "No change";
}

function qClass(q) {
  if (q === null) return "";
  if (q < 0.001) return "q < 0.001";
  if (q < 0.01) return "q < 0.01";
  if (q < 0.05) return "q < 0.05";
  return "NS";
}

function colLetter(n) {
  let s = "";
  while (n > 0) {
    const m = (n - 1) % 26;
    s = String.fromCharCode(65 + m) + s;
    n = Math.floor((n - 1) / 26);
  }
  return s;
}

function writeSheet(sheet, rows, tableName) {
  if (rows.length === 0) return;
  const width = rows[0].length;
  const end = `${colLetter(width)}${rows.length}`;
  sheet.getRange(`A1:${end}`).values = rows;
  sheet.getRange(`A1:${colLetter(width)}1`).format = {
    fill: "#1F4E79",
    font: { bold: true, color: "#FFFFFF" },
  };
  sheet.getRange(`A1:${end}`).format.borders = {
    insideHorizontal: { style: "thin", color: "#D9E2F3" },
    bottom: { style: "thin", color: "#B4C6E7" },
  };
  sheet.getRange(`A1:${end}`).format.wrapText = true;
  sheet.freezePanes.freezeRows(1);
  sheet.showGridLines = false;
  sheet.tables.add(`A1:${end}`, true, tableName);
  sheet.getRange(`A1:${end}`).format.autofitColumns();
  sheet.getRange(`A1:${end}`).format.autofitRows();
}

function setNumberFormats(sheet, rows, headers) {
  const numericHeaders = new Set(["logFC", "PValue", "FDR", "QValue", "normalized_CPM", "log2_CPM_plus_1"]);
  headers.forEach((h, idx) => {
    if (!numericHeaders.has(h)) return;
    const letter = colLetter(idx + 1);
    const fmt = h === "normalized_CPM" || h === "log2_CPM_plus_1" || h === "logFC" ? "0.000" : "0.00E+00";
    sheet.getRange(`${letter}2:${letter}${rows.length}`).format.numberFormat = fmt;
  });
}

await fs.mkdir(outDir, { recursive: true });

const statsText = await fs.readFile(statsFile, "utf8");
const expressionText = await fs.readFile(expressionFile, "utf8");
const stats = rowsToObjects(parseDelimited(statsText, "\t")).map((r) => ({
  ...r,
  logFC: asNumber(r.logFC),
  PValue: asNumber(r.PValue),
  FDR: asNumber(r.FDR),
  QValue: asNumber(r.QValue),
  significant_q_0_05: asBoolean(r["significant_q_0.05"] ?? r.significant_q_0_05),
}));
const expression = rowsToObjects(parseDelimited(expressionText, ",")).map((r) => ({
  ...r,
  normalized_CPM: asNumber(r.normalized_CPM),
  log2_CPM_plus_1: asNumber(r.log2_CPM_plus_1),
}));

stats.sort((a, b) => {
  const g = targetGeneOrder.indexOf(a.gene) - targetGeneOrder.indexOf(b.gene);
  if (g !== 0) return g;
  return a.contrast.localeCompare(b.contrast);
});

const within = stats
  .filter((r) => withinContrasts.has(r.contrast))
  .map((r) => ({
    gene: r.gene,
    comparison: contrastDisplay[r.contrast],
    contrast: r.contrast,
    logFC: r.logFC,
    PValue: r.PValue,
    FDR: r.FDR,
    QValue: r.QValue,
    q_class: qClass(r.QValue),
    significant_q_0_05: r.significant_q_0_05,
    direction: direction(r.logFC),
  }));

const interaction = stats
  .filter((r) => interactionContrasts.has(r.contrast))
  .map((r) => ({
    gene: r.gene,
    interaction_comparison: contrastDisplay[r.contrast],
    contrast: r.contrast,
    interaction_logFC: r.logFC,
    PValue: r.PValue,
    FDR: r.FDR,
    QValue: r.QValue,
    q_class: qClass(r.QValue),
    significant_q_0_05: r.significant_q_0_05,
    interpretation: r.logFC === null ? "" : r.logFC > 0
      ? "HID response is more positive or less negative in the first genotype"
      : "HID response is more negative or less positive in the first genotype",
  }));

const summaryRows = targetGeneOrder.map((gene) => {
  const sigWithin = within
    .filter((r) => r.gene === gene && r.significant_q_0_05)
    .map((r) => `${r.comparison} (${r.q_class}, logFC=${r.logFC.toFixed(3)})`);
  const sigInteraction = interaction
    .filter((r) => r.gene === gene && r.significant_q_0_05)
    .map((r) => `${r.interaction_comparison} (${r.q_class}, logFC=${r.interaction_logFC.toFixed(3)})`);
  return [
    gene,
    sigWithin.length ? sigWithin.join("; ") : "None at q < 0.05",
    sigInteraction.length ? sigInteraction.join("; ") : "None at q < 0.05",
  ];
});

const workbook = Workbook.create();

const readme = workbook.worksheets.add("README");
readme.getRange("A1:D1").values = [["Supplementary Table: Figure 6 selected genes, within-genotype and interaction statistics", "", "", ""]];
readme.getRange("A1:D1").merge();
readme.getRange("A1").format = { fill: "#1F4E79", font: { bold: true, color: "#FFFFFF", size: 14 } };
readme.getRange("A3:B11").values = [
  ["Purpose", "This workbook summarizes edgeR statistics for the 12 thyroid-related genes shown in revised Figure 6."],
  ["Within-genotype contrasts", "HID vs ND was tested separately in WT, Slc5a5KO, and Slc26a7KO mice."],
  ["Interaction contrasts", "Interaction contrasts test whether the HID-vs-ND response differs between genotypes."],
  ["Significance threshold", "q-value < 0.05."],
  ["Expression values", "Normalized CPM and log2(normalized CPM + 1) values used for Figure 6h are included."],
  ["Source statistics", statsFile],
  ["Source expression data", expressionFile],
  ["Created by", "build_figure6_supplementary_table_xlsx.mjs"],
  ["Note", "The direct Slc26a7KO vs Slc5a5KO interaction should be interpreted cautiously because fewer genes reached q < 0.05 than in KO-vs-WT interaction contrasts."],
];
readme.getRange("A3:A11").format = { fill: "#D9EAF7", font: { bold: true } };
readme.getRange("A3:B11").format.wrapText = true;
readme.getRange("A3:B11").format.borders = { preset: "all", style: "thin", color: "#D9E2F3" };
readme.getRange("A:B").format.autofitColumns();
readme.showGridLines = false;

const summary = workbook.worksheets.add("Summary_12genes");
const summaryTable = [["gene", "significant_within_genotype_HID_vs_ND", "significant_interaction"], ...summaryRows];
writeSheet(summary, summaryTable, "Summary12Genes");
summary.getRange("A:A").format.columnWidth = 12;
summary.getRange("B:C").format.columnWidth = 72;
summary.getRange("A1:C13").format.rowHeight = 34;
summary.getRange("A1:C1").format.rowHeight = 26;

const withinSheet = workbook.worksheets.add("Within_genotype");
const withinHeaders = Object.keys(within[0]);
const withinRows = [withinHeaders, ...within.map((r) => withinHeaders.map((h) => r[h]))];
writeSheet(withinSheet, withinRows, "WithinGenotypeStats");
setNumberFormats(withinSheet, withinRows, withinHeaders);
withinSheet.getRange("A:J").format.columnWidth = 18;
withinSheet.getRange("B:B").format.columnWidth = 32;
withinSheet.getRange("C:C").format.columnWidth = 34;
withinSheet.getRange("J:J").format.columnWidth = 36;

const interactionSheet = workbook.worksheets.add("Interaction");
const interactionHeaders = Object.keys(interaction[0]);
const interactionRows = [interactionHeaders, ...interaction.map((r) => interactionHeaders.map((h) => r[h]))];
writeSheet(interactionSheet, interactionRows, "InteractionStats");
setNumberFormats(interactionSheet, interactionRows, interactionHeaders);
interactionSheet.getRange("A:J").format.columnWidth = 18;
interactionSheet.getRange("B:B").format.columnWidth = 48;
interactionSheet.getRange("C:C").format.columnWidth = 48;
interactionSheet.getRange("J:J").format.columnWidth = 54;

const fullSheet = workbook.worksheets.add("Full_statistics");
const fullHeaders = ["gene", "contrast_label", "contrast", "logFC", "PValue", "FDR", "QValue", "significant_q_0_05", "stars"];
const fullRows = [fullHeaders, ...stats.map((r) => fullHeaders.map((h) => r[h]))];
writeSheet(fullSheet, fullRows, "FullFigure6Stats");
setNumberFormats(fullSheet, fullRows, fullHeaders);
fullSheet.getRange("A:I").format.columnWidth = 18;
fullSheet.getRange("B:C").format.columnWidth = 44;

const expressionSheet = workbook.worksheets.add("Expression_plot_data");
const expressionHeaders = ["gene", "sample", "normalized_CPM", "log2_CPM_plus_1", "genotype", "diet", "genotype_label"];
const expressionRows = [expressionHeaders, ...expression.map((r) => expressionHeaders.map((h) => r[h]))];
writeSheet(expressionSheet, expressionRows, "ExpressionPlotData");
setNumberFormats(expressionSheet, expressionRows, expressionHeaders);
expressionSheet.getRange("A:G").format.columnWidth = 18;
expressionSheet.getRange("B:B").format.columnWidth = 22;

for (const sheet of workbook.worksheets.items) {
  const used = sheet.getUsedRange();
  used.format.font = { name: "Arial", size: 10 };
}

const previewDir = path.join(outDir, "preview");
await fs.mkdir(previewDir, { recursive: true });
for (const sheetName of ["README", "Summary_12genes", "Within_genotype", "Interaction"]) {
  const preview = await workbook.render({ sheetName, autoCrop: "all", scale: 1, format: "png" });
  await fs.writeFile(path.join(previewDir, `${sheetName}.png`), new Uint8Array(await preview.arrayBuffer()));
}

const xlsx = await SpreadsheetFile.exportXlsx(workbook);
await xlsx.save(outputFile);
console.log(outputFile);
