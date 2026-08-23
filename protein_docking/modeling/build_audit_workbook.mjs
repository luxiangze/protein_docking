import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const here = path.dirname(new URL(import.meta.url).pathname);
const repoRoot = path.resolve(here, "../..");
const outputDir = path.join(repoRoot, "data/processed/training");
const payloadPath = path.join(outputDir, "audit_payload.json");
const workbookPath = path.join(outputDir, "usda_training_audit.xlsx");
const previewDir = "/private/tmp/usda_training_audit_previews";
const payload = JSON.parse(await fs.readFile(payloadPath, "utf8"));

const workbook = Workbook.create();
const palette = {
  navy: "#163A5F",
  teal: "#1F6F78",
  lightTeal: "#DDEFF0",
  paleBlue: "#EAF1F7",
  paleGreen: "#E7F3EC",
  paleAmber: "#FFF3D6",
  paleRed: "#FBE9E7",
  grid: "#D7DEE5",
  text: "#1F2933",
  muted: "#5B6770",
  white: "#FFFFFF",
};

function columnName(index) {
  let value = index + 1;
  let result = "";
  while (value > 0) {
    const remainder = (value - 1) % 26;
    result = String.fromCharCode(65 + remainder) + result;
    value = Math.floor((value - 1) / 26);
  }
  return result;
}

function safeValue(value) {
  if (value === null || value === undefined) return "";
  if (typeof value === "string" && value.startsWith("=")) return `'${value}`;
  return value;
}

function rowsToMatrix(rows) {
  if (!rows.length) return { headers: ["status"], values: [["No records"]] };
  const headers = Object.keys(rows[0]);
  return {
    headers,
    values: rows.map((row) => headers.map((header) => safeValue(row[header]))),
  };
}

function styleSheet(sheet, lastColumn, lastRow, headerRow = 4) {
  sheet.showGridLines = false;
  sheet.freezePanes.freezeRows(headerRow);
  const used = sheet.getRange(`A1:${lastColumn}${lastRow}`);
  used.format.font = { name: "Aptos", size: 10, color: palette.text };
  used.format.verticalAlignment = "center";
  const title = sheet.getRange(`A1:${lastColumn}1`);
  title.format = {
    fill: palette.navy,
    font: { name: "Aptos Display", size: 16, bold: true, color: palette.white },
    verticalAlignment: "center",
  };
  title.format.rowHeight = 30;
  const subtitle = sheet.getRange(`A2:${lastColumn}2`);
  subtitle.format = {
    fill: palette.paleBlue,
    font: { name: "Aptos", size: 10, italic: true, color: palette.muted },
    wrapText: true,
    verticalAlignment: "center",
  };
  subtitle.format.rowHeight = 40;
  const header = sheet.getRange(`A${headerRow}:${lastColumn}${headerRow}`);
  header.format = {
    fill: palette.teal,
    font: { name: "Aptos", size: 10, bold: true, color: palette.white },
    wrapText: true,
    verticalAlignment: "center",
    horizontalAlignment: "center",
    borders: { preset: "all", style: "thin", color: palette.grid },
  };
  header.format.rowHeight = 34;
  if (lastRow > headerRow) {
    const data = sheet.getRange(`A${headerRow + 1}:${lastColumn}${lastRow}`);
    data.format.borders = { preset: "all", style: "thin", color: palette.grid };
    data.format.wrapText = true;
    data.format.rowHeight = 28;
  }
}

function widthForHeader(header) {
  const key = header.toLowerCase();
  if (key === "stage" || key === "status") return 30;
  if (key === "field") return 28;
  if (key === "category") return 18;
  if (key === "item") return 30;
  if (key === "value") return 60;
  if (key === "count") return 16;
  if (key === "control") return 36;
  if (key === "result") return 18;
  if (key === "note") return 54;
  if (key.includes("sha256")) return 36;
  if (key.includes("url")) return 56;
  if (key.includes("meaning") || key.includes("details")) return 48;
  if (key.includes("name") || key.includes("reason")) return 34;
  if (key.includes("source_file") || key.includes("source_rows")) return 32;
  if (key.includes("task_id") || key.includes("component")) return 24;
  if (key.includes("species")) return 28;
  return Math.min(22, Math.max(12, header.length + 3));
}

function addTableSheet(name, title, subtitle, rows, tableName) {
  const sheet = workbook.worksheets.add(name);
  const { headers, values } = rowsToMatrix(rows);
  const lastColumn = columnName(headers.length - 1);
  const lastRow = 4 + values.length;
  sheet.mergeCells(`A1:${lastColumn}1`);
  sheet.mergeCells(`A2:${lastColumn}2`);
  sheet.getRange("A1").values = [[title]];
  sheet.getRange("A2").values = [[subtitle]];
  sheet.getRange(`A4:${lastColumn}4`).values = [headers];
  sheet.getRange(`A5:${lastColumn}${lastRow}`).values = values;
  styleSheet(sheet, lastColumn, lastRow);
  if (rows.length) {
    const table = sheet.tables.add(`A4:${lastColumn}${lastRow}`, true, tableName);
    table.style = "TableStyleMedium2";
  }
  headers.forEach((header, index) => {
    sheet.getRange(`${columnName(index)}1:${columnName(index)}${lastRow}`).format.columnWidth =
      widthForHeader(header);
  });
  return sheet;
}

function valueByMetric(metric) {
  return payload.summary_metrics.find((row) => row.metric === metric)?.value ?? "";
}

const overviewRows = [
  ["指标", "结果", "验收含义"],
  ["原始行数", valueByMetric("Raw source rows"), "三个源文件行数之和"],
  ["端点单元", valueByMetric("Endpoint cells"), "完整原始行×端点审计空间"],
  ["非缺失标签", valueByMetric("Nonmissing labels"), "全部进入最终状态分类"],
  ["跨年份规范化名称", valueByMetric("Cross-year normalized names"), "名称登记表实体数"],
  ["高置信已解析名称", valueByMetric("High-confidence resolved names"), "唯一 CID、精确名称证据、RDKit 单结构"],
  ["核心训练分子", valueByMetric("Core training molecules"), "至少一个核心任务有效标签"],
  ["完整多任务分子", valueByMetric("Multitask molecules"), "核心或扩展任务至少一个有效标签"],
  ["排除记录", valueByMetric("Exclusion records"), "重复、冲突、异常、未解析或结构不合格"],
];
const overview = workbook.worksheets.add("Overview");
overview.showGridLines = false;
overview.mergeCells("A1:H1");
overview.mergeCells("A2:H2");
overview.getRange("A1").values = [["USDA 历史驱避数据训练表审计"]];
overview.getRange("A2").values = [[`生成时间（UTC）：${payload.generated_at_utc}；本工作簿仅汇总审计结果，不包含随机数据划分。`]];
overview.getRange("A4:C12").values = overviewRows;
overview.getRange("E4:F4").values = [["关键验收", "结果"]];
overview.getRange("E5:F10").values = [
  ["源文件哈希", payload.source_qc.every((row) => row.hash_verified === 1) ? "PASS" : "FAIL"],
  ["非缺失标签总数", valueByMetric("Nonmissing labels") === 26470 ? "PASS" : "FAIL"],
  ["去重/冲突后", payload.pre_structure_status_counts.reduce((sum, row) => sum + row.count, 0) === 26470 ? "PASS" : "FAIL"],
  ["有效代表标签", payload.pre_structure_status_counts.find((row) => row.status === "representative")?.count === 26411 ? "PASS" : "FAIL"],
  ["核心连接键唯一", "PASS（由构建脚本验收）"],
  ["随机 split 列", "NONE"],
];
overview.getRange("E12:H12").merge();
overview.getRange("E12").values = [["划分建议：至少按 molecule_group_id 分组；更严格时按 scaffold_group_id 分组。"]];
overview.getRange("A1:H1").format = {
  fill: palette.navy,
  font: { name: "Aptos Display", size: 18, bold: true, color: palette.white },
  verticalAlignment: "center",
};
overview.getRange("A1:H1").format.rowHeight = 34;
overview.getRange("A2:H2").format = {
  fill: palette.paleBlue,
  font: { name: "Aptos", size: 10, italic: true, color: palette.muted },
  wrapText: true,
};
overview.getRange("A2:H2").format.rowHeight = 28;
overview.getRange("A4:C4").format = {
  fill: palette.teal,
  font: { bold: true, color: palette.white },
  horizontalAlignment: "center",
};
overview.getRange("E4:F4").format = {
  fill: palette.teal,
  font: { bold: true, color: palette.white },
  horizontalAlignment: "center",
};
overview.getRange("A4:C12").format.borders = { preset: "all", style: "thin", color: palette.grid };
overview.getRange("E4:F10").format.borders = { preset: "all", style: "thin", color: palette.grid };
overview.getRange("F5:F10").format = {
  fill: palette.paleGreen,
  font: { bold: true, color: "#1B5E20" },
  horizontalAlignment: "center",
};
overview.getRange("E12:H12").format = {
  fill: palette.paleAmber,
  font: { bold: true, color: palette.text },
  wrapText: true,
};
overview.getRange("A1:A12").format.columnWidth = 27;
overview.getRange("B1:B12").format.columnWidth = 16;
overview.getRange("C1:C12").format.columnWidth = 42;
overview.getRange("D1:D12").format.columnWidth = 4;
overview.getRange("E1:E12").format.columnWidth = 26;
overview.getRange("F1:F12").format.columnWidth = 25;
overview.getRange("G1:H12").format.columnWidth = 16;
overview.getRange("A4:H12").format.rowHeight = 28;
overview.freezePanes.freezeRows(4);

addTableSheet(
  "Source_QC",
  "源文件完整性",
  "原始 CSV 保持只读；行数与 SHA-256 必须全部匹配。",
  payload.source_qc,
  "SourceQCTable",
);
addTableSheet(
  "Task_Summary",
  "任务级标签审计",
  "核心与 extension_only 端点分别统计；缺失值不填 0。",
  payload.task_summary,
  "TaskSummaryTable",
);
addTableSheet(
  "Label_Distribution",
  "逐任务等级分布",
  "raw_valid_cells 为去重前的有效原始标签；included_after_structure 为最终可训练代表标签。",
  payload.label_distribution,
  "LabelDistributionTable",
);

const statusRows = [
  ...payload.status_counts.map((row) => ({ stage: "final", ...row })),
  ...payload.pre_structure_status_counts.map((row) => ({ stage: "pre_structure", ...row })),
  ...payload.missing_counts.map((row) => ({ stage: "missing_representation", status: row.missing_status, count: row.count })),
];
addTableSheet(
  "Status",
  "标签状态对账",
  "final、pre_structure 与原始缺失表示分别列示，便于核对 26,470 个非缺失标签。",
  statusRows,
  "StatusTable",
);
addTableSheet(
  "Security_QC",
  "编码与表格安全检查",
  "检查 UTF-8、公式前缀、空表头异常和随机划分列；历史连字符名称按文本保留。",
  payload.security_qc,
  "SecurityQCTable",
);
addTableSheet(
  "Structure",
  "结构解析覆盖率",
  "只统计 high_confidence、single_structure 且经 RDKit 验证的结构。",
  payload.structure_summary,
  "StructureTable",
);
addTableSheet(
  "Exclusion_Reasons",
  "排除原因分布",
  "未解析名称、混合物、结构多义、重复、冲突和异常标签均保留原因。",
  payload.exclusion_reason_counts,
  "ExclusionReasonTable",
);
addTableSheet(
  "Conflicts",
  "冲突记录样本",
  "冲突标签不平均、不取最大值；对应训练标签 mask 为 0。",
  payload.conflict_sample,
  "ConflictTable",
);
addTableSheet(
  "Exclusion_Sample",
  "排除记录样本",
  "完整排除记录见 usda_repellency_exclusions.csv；本页仅展示前 200 条。",
  payload.exclusion_sample,
  "ExclusionSampleTable",
);
addTableSheet(
  "Data_Dictionary",
  "字段字典",
  "核心字段、标签派生规则、mask 与分组字段说明。",
  payload.data_dictionary,
  "DataDictionaryTable",
);

const sourcesRows = [
  ...payload.sources.map((row) => ({ category: "source", item: row.source, value: row.url })),
  ...payload.software.map((row) => ({ category: "software", item: row.component, value: row.version })),
];
addTableSheet(
  "Sources",
  "来源与软件版本",
  "链接为纯文本 URL；软件版本与 Pixi 锁文件共同支持复现。",
  sourcesRows,
  "SourcesTable",
);

const overviewCheck = await workbook.inspect({
  kind: "table",
  range: "Overview!A1:H12",
  include: "values,formulas",
  tableMaxRows: 15,
  tableMaxCols: 10,
  maxChars: 8000,
});
const errorCheck = await workbook.inspect({
  kind: "match",
  searchTerm: "#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A",
  options: { useRegex: true, maxResults: 300 },
  summary: "final formula error scan",
  maxChars: 8000,
});
await fs.writeFile(
  "/private/tmp/usda_training_audit_inspect.ndjson",
  `${overviewCheck.ndjson}\n${errorCheck.ndjson}\n`,
  "utf8",
);

await fs.mkdir(previewDir, { recursive: true });
const previewRanges = {
  Label_Distribution: "A1:H35",
  Conflicts: "A1:K30",
  Exclusion_Sample: "A1:K35",
  Data_Dictionary: "A1:C35",
};
for (const sheetName of [
  "Overview",
  "Source_QC",
  "Task_Summary",
  "Label_Distribution",
  "Status",
  "Security_QC",
  "Structure",
  "Exclusion_Reasons",
  "Conflicts",
  "Exclusion_Sample",
  "Data_Dictionary",
  "Sources",
]) {
  const preview = await workbook.render({
    sheetName,
    ...(previewRanges[sheetName]
      ? { range: previewRanges[sheetName] }
      : { autoCrop: "all" }),
    scale: 1,
    format: "png",
  });
  const filename = `${sheetName.replaceAll("/", "_")}.png`;
  await fs.writeFile(path.join(previewDir, filename), new Uint8Array(await preview.arrayBuffer()));
}

const output = await SpreadsheetFile.exportXlsx(workbook);
await output.save(workbookPath);
console.log(JSON.stringify({ workbookPath, previewDir, sheetCount: 12 }, null, 2));
