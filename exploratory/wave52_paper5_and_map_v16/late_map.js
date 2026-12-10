// Append the audited checkpoints before drawing the historical SVG.
const startLane = LANES.length;
const rowLabels = ["W49–51 · FIRST AUDITS", "W51 · REBUILDS", "W51 · R3/R4 AUDITS", "W51 · FINAL AUDITS"];
rowLabels.forEach((title, index) => {
  LANES.push({y: 6725 + index * 108, h: 100, title, color:"#eff6ff",
    border:"#bfdbfe", labelColor:"#1d4ed8"});
});
const previousPr = {89:87, 90:86, 91:89, 93:92, 94:93, 95:94, 96:91,
  97:95, 98:96, 99:97, 100:99, 101:100};
latePullRequests.forEach(({pr, sha, title, evidence}, index) => {
  const {x, w} = COLUMNS[index % COLUMNS.length];
  const lane = startLane + Math.floor(index / COLUMNS.length);
  const amended = title.includes("(AMENDED)");
  const obstructed = title.includes("(REFUTED)") || title.includes("(OBSTRUCTED");
  const badge = amended ? ["Amended", "b-cond"] :
    obstructed ? ["Refuted or obstructed", "b-nogo"] : ["Merged checkpoint", "b-pass"];
  const nums = evidence.map(({report, verdict}) => verdict ? report + " · " + verdict : report);
  const id = "pr" + pr;
  NODES.push({id, lane, x, y:LANES[lane].y + 10, w, h:80,
    title:title.replace(/^Wave \d+(?: Track \d+)?: /, "").replace(/ \(#\d+\)$/, ""),
    sub:"PR #" + pr + " · " + sha.slice(0,8), cats:["wave49_51"], badge,
    meta:sha, plain:title, why:"The PR ledger records the merge and its archived outcome. The certification tab reflects subsequent audits.", nums});
  if (previousPr[pr]) EDGES.push(["pr" + previousPr[pr], id]);
});
FOOT_LABELS.unshift(["wave49_51", "Wave 49–51 checkpoint →"]);
const svg = document.getElementById("mapSvg");
