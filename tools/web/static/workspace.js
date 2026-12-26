"use strict";

const $ = id => document.getElementById(id);
const pageSize = 10;
const selection = new Map();
const titles = { report: "Pair report", setup: "Data setup", review: "Conjugation review" };
const coverageLabels = { both: "Both targets", one: "One target", neither: "Neither", unknown: "Unknown" };
const cohortLabels = { MEL: "Melanoma", SKCM: "Cutaneous melanoma", LUAD: "Lung adenocarcinoma" };
const formatCount = new Intl.NumberFormat();
let workspace = { pairs: [], data_groups: [] };
let matching = [];
let currentPage = 0;
let duplicateIds = new Set();
let screenId = null;
let reviewRunning = false;

function element(tag, text, className) {
  const node = document.createElement(tag);
  if (text !== undefined) node.textContent = text;
  if (className) node.className = className;
  return node;
}

function showView(view) {
  for (const id of Object.keys(titles)) $("view-" + id).hidden = id !== view;
  for (const button of document.querySelectorAll(".sidebar [data-view]")) {
    if (button.dataset.view === view) button.setAttribute("aria-current", "page");
    else button.removeAttribute("aria-current");
  }
  $("breadcrumb").textContent = titles[view];
  if (view === "review") renderReview();
}

function labelFor(pair) {
  return pair.targets.map(target => target.gene).join(" × ");
}

function isReviewable(pair) {
  return pair.coverage === "both" && !duplicateIds.has(pair.pair_id);
}

function renderSummary() {
  const cohorts = [...new Set(workspace.pairs.map(pair => pair.cancer_id))];
  const display = cohorts.map(id => cohortLabels[id] ? cohortLabels[id] + " (" + id + ")" : id).join(", ");
  if (workspace.report) {
    $("report-context").textContent = [display, workspace.report].filter(Boolean).join(" · ");
  } else {
    $("report-context").textContent = "Open a saved degrader report with the --report launch option.";
  }
  $("metric-total").textContent = formatCount.format(workspace.pairs.length);
  $("metric-both").textContent = formatCount.format(workspace.pairs.filter(pair => pair.coverage === "both").length);
  $("metric-shared").textContent = formatCount.format(workspace.pairs.filter(pair => pair.shared_compounds > 0).length);
}

function showDetail(pair) {
  $("detail-title").textContent = labelFor(pair);
  $("detail-id").textContent = pair.cancer_id + " · " + pair.pair_id;
  const content = $("detail-content");
  content.replaceChildren();
  for (const target of pair.targets) {
    const card = element("section", undefined, "detail-card");
    card.append(element("h3", target.gene + " · " + target.accession));
    card.append(element("p", formatCount.format(target.compound_count) + " catalog matches", "muted"));
    if (target.compound_names.length) {
      const list = element("ul");
      for (const name of target.compound_names) list.append(element("li", name));
      card.append(list);
    }
    content.append(card);
  }
  const safety = element("section", undefined, "detail-card");
  safety.append(element("h3", "Pathway safety evidence"));
  if (!pair.assessments.length) safety.append(element("p", "No assessment recorded", "muted"));
  for (const item of pair.assessments) {
    const label = item.anchor && item.effector ?
      item.pathway + " · " + item.anchor + " → " + item.effector : item.pathway;
    const score = item.score === null ? "Score unavailable" : item.score + " / 10";
    safety.append(element("p", [label, score, item.status].filter(Boolean).join(" · "), "muted"));
  }
  if (pair.shared_compounds) {
    safety.append(element("p", pair.shared_compounds + " shared compound hits in the catalog", "muted"));
  }
  content.append(safety);
  $("pair-detail").showModal();
}

function updateSelection() {
  const count = selection.size;
  $("review-selection").disabled = count === 0;
  $("review-selection").textContent = count ? "Review selected (" + count + ")" : "Review selected";
  $("nav-selection").hidden = count === 0;
  $("nav-selection").textContent = count;
}

function pairRow(pair) {
  const row = element("tr");
  const choice = element("input");
  choice.type = "checkbox";
  choice.setAttribute("aria-label", "Select " + labelFor(pair));
  choice.disabled = !isReviewable(pair);
  choice.checked = selection.has(pair.pair_id);
  choice.addEventListener("change", () => {
    if (choice.checked) selection.set(pair.pair_id, pair);
    else selection.delete(pair.pair_id);
    updatePageSelection(pageRows());
  });
  row.insertCell().append(choice);

  const pairCell = row.insertCell();
  const link = element("button", labelFor(pair), "pair-link");
  link.type = "button";
  link.addEventListener("click", () => showDetail(pair));
  pairCell.append(link, element("small", pair.pair_id));
  row.insertCell().append(element("span", pair.pathway || "Unknown", "pill"));

  const coverage = row.insertCell();
  const tone = pair.coverage === "both" ? " good" : pair.coverage === "one" ? " warn" : "";
  coverage.append(element("span", coverageLabels[pair.coverage] || "Unknown", "pill" + tone));
  coverage.append(element("small", pair.targets.map(target => formatCount.format(target.compound_count)).join(" + ") + " matches"));

  const safety = row.insertCell();
  if (pair.assessments.length > 1) {
    safety.append(element("span", "View assessments", "muted"));
  } else if (pair.assessments.length === 1) {
    const item = pair.assessments[0];
    safety.append(element("span", item.score === null ? "—" : item.score + " / 10", "score"));
    if (item.status) safety.append(element("small", item.status === "insufficient" ? "Insufficient evidence" : item.status));
  } else {
    safety.textContent = "—";
  }

  const arrow = element("button", "›", "arrow");
  arrow.type = "button";
  arrow.setAttribute("aria-label", "Open " + labelFor(pair));
  arrow.addEventListener("click", () => showDetail(pair));
  row.insertCell().append(arrow);
  return row;
}

function pageRows() {
  return matching.slice(currentPage * pageSize, (currentPage + 1) * pageSize);
}

function updatePageSelection(page) {
  const selectable = page.filter(isReviewable);
  const checked = selectable.filter(pair => selection.has(pair.pair_id)).length;
  $("select-page").disabled = selectable.length === 0;
  $("select-page").checked = checked > 0 && checked === selectable.length;
  $("select-page").indeterminate = checked > 0 && checked < selectable.length;
  updateSelection();
}

function renderRows() {
  const page = pageRows();
  $("pair-rows").replaceChildren(...page.map(pairRow));
  $("empty-pairs").hidden = matching.length > 0;
  $("empty-pairs").textContent = workspace.report ? "No pairs match these filters." : "No screening report loaded.";
  const start = currentPage * pageSize;
  $("visible-count").textContent = matching.length
    ? formatCount.format(start + 1) + "–" + formatCount.format(start + page.length)
      + " of " + formatCount.format(matching.length) + " pairs"
    : "0 pairs";
  $("previous-page").disabled = currentPage === 0;
  $("next-page").disabled = start + page.length >= matching.length;
  $("export-pairs").disabled = matching.length === 0;
  updatePageSelection(page);
}

function filterRows() {
  const search = $("pair-search").value.trim().toLowerCase();
  const coverage = $("coverage").value;
  const pathway = $("pathway").value;
  matching = workspace.pairs.filter(pair => {
    return (coverage === "all" || pair.coverage === coverage)
      && (pathway === "all" || pair.assessments.some(item => item.pathway === pathway) || pair.pathway === pathway)
      && (!search || [labelFor(pair), pair.pair_id, pair.cancer_id].join(" ").toLowerCase().includes(search));
  });
  currentPage = 0;
  renderRows();
}

function renderDataGroups() {
  const groups = $("data-groups");
  groups.replaceChildren();
  for (const group of workspace.data_groups) {
    const details = element("details", undefined, "panel");
    const summary = element("summary", group.name);
    const present = group.files.filter(file => file.present).length;
    const complete = present === group.files.length;
    summary.append(element("span", present + " / " + group.files.length + " present", complete ? "pill good" : "pill warn"));
    const list = element("ul");
    for (const file of group.files) {
      const row = element("li");
      row.append(element("code", file.path), element("span", file.present ? "Present" : "Missing", file.present ? "pill good" : "pill warn"));
      list.append(row);
    }
    details.append(summary, list);
    groups.append(details);
  }
}

function renderReview() {
  const list = $("review-list");
  list.replaceChildren();
  for (const pair of selection.values()) {
    const item = element("li");
    const remove = element("button", "Remove", "button secondary");
    remove.type = "button";
    remove.disabled = reviewRunning;
    remove.setAttribute("aria-label", "Remove " + labelFor(pair));
    remove.addEventListener("click", () => {
      selection.delete(pair.pair_id);
      renderRows();
      renderReview();
    });
    item.append(element("strong", labelFor(pair)), remove);
    list.append(item);
  }
  $("review-empty").hidden = selection.size > 0;
  $("review-search-panel").hidden = selection.size === 0 && !reviewRunning
    && !$("review-results").childElementCount;
  $("run-review").disabled = reviewRunning || selection.size === 0 || selection.size > 10;
}

function resultLink(url, text) {
  if (!url || !/^https?:\/\//i.test(url)) return element("span", text);
  const link = element("a", text);
  link.href = url;
  link.target = "_blank";
  link.rel = "noopener noreferrer";
  return link;
}

function renderReviewResults(report, labels) {
  const results = $("review-results");
  results.replaceChildren();
  for (const pair of report.pairs) {
    const card = element("section", undefined, "detail-card");
    card.append(element("h3", labels.get(pair.pair_id) || pair.pair_id));
    const status = pair.search_status === "partial" ? "Incomplete search" : "Search complete";
    card.append(element("p", status + " · " + pair.publications.length + " publications · "
      + pair.reactions.length + " structural leads", "muted"));
    const evidence = element("ul");
    for (const publication of pair.publications) {
      for (const passage of publication.passages) {
        const item = element("li");
        item.append(resultLink(passage.source_url, publication.title || publication.publication_id));
        item.append(element("p", passage.text, "muted"));
        evidence.append(item);
      }
    }
    for (const reaction of pair.reactions) {
      const item = element("li");
      item.append(resultLink(reaction.source_url, "Structural lead " + reaction.reaction_id));
      if (reaction.patent_url) {
        item.append(" · ", resultLink(reaction.patent_url, reaction.patent_number || "Patent"));
      }
      evidence.append(item);
    }
    if (evidence.childElementCount) card.append(evidence);
    results.append(card);
  }
}

async function jsonRequest(url, options) {
  const response = await fetch(url, options);
  const result = await response.json();
  if (!response.ok) throw new Error(result.error || "The server could not complete the request.");
  return result;
}

async function runJob(url, request, status) {
  status.textContent = "Starting…";
  const job = await jsonRequest(url, {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(request),
  });
  while (true) {
    const state = await jsonRequest("/api/jobs/" + job.job_id);
    status.textContent = state.stage;
    if (state.status === "done") return { id: job.job_id, result: state.result };
    if (state.status === "error") throw new Error(state.stage);
    await new Promise(resolve => setTimeout(resolve, 1200));
  }
}

function downloadCsv() {
  const columns = ["cancer_id", "pair_id", "target_a", "target_b", "pathway", "coverage", "compounds_a", "compounds_b"];
  const records = matching.map(pair => [
    pair.cancer_id, pair.pair_id, pair.targets[0].gene, pair.targets[1].gene,
    pair.pathway, pair.coverage, pair.targets[0].compound_count, pair.targets[1].compound_count,
  ]);
  const csv = [columns, ...records].map(row => row.map(value => {
    const text = String(value ?? "");
    const safe = /^[=+@\-\t\r]/.test(text) ? "'" + text : text;
    return '"' + safe.replaceAll('"', '""') + '"';
  }).join(",")).join("\r\n");
  const url = URL.createObjectURL(new Blob([csv], { type: "text/csv;charset=utf-8" }));
  const link = element("a");
  link.href = url;
  link.download = "dual-target-pairs.csv";
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

for (const button of document.querySelectorAll("[data-view]")) {
  button.addEventListener("click", () => showView(button.dataset.view));
}
$("pair-search").addEventListener("input", filterRows);
for (const id of ["coverage", "pathway"]) $(id).addEventListener("change", filterRows);
$("previous-page").addEventListener("click", () => { currentPage--; renderRows(); });
$("next-page").addEventListener("click", () => { currentPage++; renderRows(); });
$("select-page").addEventListener("change", event => {
  for (const pair of pageRows().filter(isReviewable)) {
    if (event.target.checked) selection.set(pair.pair_id, pair);
    else selection.delete(pair.pair_id);
  }
  renderRows();
});
$("review-selection").addEventListener("click", () => showView("review"));
$("export-pairs").addEventListener("click", downloadCsv);
$("new-screen").addEventListener("click", () => {
  $("cancer-input").value = "";
  if (!$("run-screen").disabled) $("screen-status").textContent = "";
  $("screen-dialog").showModal();
});
$("screen-form").addEventListener("submit", async event => {
  event.preventDefault();
  $("run-screen").disabled = true;
  try {
    const job = await runJob("/api/screens", {
      cancer: $("cancer-input").value,
      pathway: $("screen-pathway").value,
      limit: Number($("screen-limit").value),
    }, $("screen-status"));
    screenId = job.id;
    updateWorkspace({ ...workspace, ...job.result });
    $("screen-dialog").close();
    showView("report");
  } catch (error) {
    $("screen-status").textContent = error.message;
  } finally {
    $("run-screen").disabled = false;
  }
});
$("run-review").addEventListener("click", async () => {
  reviewRunning = true;
  renderReview();
  const labels = new Map([...selection].map(([id, pair]) => [id, labelFor(pair)]));
  $("review-results").replaceChildren();
  try {
    const job = await runJob("/api/reviews", {
      pair_ids: [...labels.keys()], screen_id: screenId,
    }, $("review-status"));
    renderReviewResults(job.result, labels);
    $("review-status").textContent = "Review complete for " + job.result.searched_count + " selected pairs.";
  } catch (error) {
    $("review-status").textContent = error.message;
  } finally {
    reviewRunning = false;
    renderReview();
  }
});

function updateWorkspace(data) {
  workspace = data;
  selection.clear();
  $("review-results").replaceChildren();
  $("review-status").textContent = "";
  const seen = new Set();
  duplicateIds = new Set();
  for (const pair of workspace.pairs.filter(row => row.coverage === "both")) {
    if (seen.has(pair.pair_id)) duplicateIds.add(pair.pair_id);
    seen.add(pair.pair_id);
  }
  $("pair-search").value = "";
  $("pathway").value = "all";
  $("coverage").value = workspace.pairs.some(pair => pair.coverage === "both") ? "both" : "all";
  const notes = [...(workspace.warnings || [])];
  for (const [pathway, counts] of Object.entries(workspace.pathway_stats || {})) {
    const unit = pathway === "RIPTAC-like" ? "orientations" : "pairs";
    let text = pathway + " completed: " + formatCount.format(counts.candidates) + " " + unit
      + " found, " + formatCount.format(counts.shortlisted) + " screened for safety, "
      + formatCount.format(counts.eligible) + " passed.";
    if (pathway === "RIPTAC-like") {
      text += " " + formatCount.format(counts.anchors) + " anchors and "
        + formatCount.format(counts.effectors) + " effectors qualified.";
    }
    notes.push(text);
  }
  if (workspace.excluded_count) notes.push(workspace.excluded_count + " candidates excluded by safety.");
  $("screen-notice").textContent = notes.join(" ");
  $("screen-notice").hidden = notes.length === 0;
  renderSummary();
  filterRows();
  renderDataGroups();
}

jsonRequest("/api/workspace")
  .then(updateWorkspace)
  .catch(() => {
    $("report-context").textContent = "Could not load the local workspace. Reload this page to retry.";
  });
