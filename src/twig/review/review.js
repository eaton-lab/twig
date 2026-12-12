"use strict";

const $ = id => document.getElementById(id);
const fragment = location.hash.slice(1);
const sectionLink = fragment && document.getElementById(fragment);
const token = (sectionLink ? "" : fragment) || sessionStorage.getItem("twig-token");
if (token) sessionStorage.setItem("twig-token", token);
if (!sectionLink) history.replaceState(null, "", location.pathname + location.search);
let queue,
  family,
  group,
  selected,
  pendingMembers = new Set(),
  isoformOrigin,
  latestPreview,
  loadSequence = 0;
const unavailable = "unassessed";
const node = (tag, text) => {
  const e = document.createElement(tag);
  if (text !== undefined) e.textContent = text;
  return e;
};
function options(el, entries, choice) {
  el.replaceChildren(...entries.map(([value, label]) => new Option(label, value)));
  if (choice !== undefined && entries.some(([key]) => key === choice)) el.value = choice;
}
function table(el, rows, fields, emptyMessage = unavailable) {
  el.replaceChildren();
  if (!rows?.length) {
    el.textContent = emptyMessage;
    return;
  }
  const t = node("table"),
    head = t.createTHead().insertRow(),
    body = t.createTBody();
  const columns = fields || Object.keys(rows[0]);
  columns.forEach(k => head.append(node("th", k.replaceAll("_", " "))));
  rows.forEach(row => {
    const tr = body.insertRow();
    columns.forEach(k => {
      const v = row[k];
      tr.insertCell().textContent = v == null || v === "" ? unavailable : typeof v === "object" ? JSON.stringify(v) : String(v);
    });
  });
  const wrapper = node("div");
  wrapper.className = "scroll";
  wrapper.append(t);
  el.append(wrapper);
}
async function api(path, body) {
  const headers = {
    Authorization: "Bearer " + token
  };
  const req = {
    headers
  };
  if (body) {
    req.method = "POST";
    headers["Content-Type"] = "application/json";
    req.body = JSON.stringify(body);
  }
  const res = await fetch("/api/" + path, req),
    data = await res.json();
  if (!res.ok) throw Error(data.error || res.statusText);
  return data;
}
function notice(error) {
  $("notice").textContent = error.message || error;
}
function label(pid) {
  return family.placements[pid]?.source_protein || pid.split("__").at(-1).replaceAll("_5f", "_");
}
function pretty(pid) {
  return (family.copies[pid]?.taxon || "").replace(/^([A-Z])[a-z]+_(?=[a-z])/, "$1. ").replaceAll("_", " ") + " · " + label(pid);
}
const screen = () => family.tree?.screen;
const percent = value => value != null && value !== "" && Number.isFinite(Number(value)) ? (100 * Number(value)).toFixed(1) + "%" : "—";
const readable = text => (text || "").replaceAll("_", " ");
const pairId = () => $("peer").value;
const highlight = p => p === selected ? "active" : p === pairId() ? "peer" : "";
const taxon = p => family.copies[p]?.taxon;
const referenceGene = p => family.placements[p]?.genomic_genes || "—";
const alignmentBlockCodons = 32;
function inventory() {
  return queue.groups.find(r => r.id === group);
}
const reasonNames = {
  disputed_terminal_interval: "Disputed coding end",
  weak_shared_core: "Weak shared alignment core",
  rare_reference_locus: "Rare reference locus",
  overlapping_reference_span: "Overlapping reference matches",
  copy_assessment: "Recorded copy assessment",
  alignment_only_nomination: "Alignment-only screen",
  trinity_corset_disagreement: "Same Trinity gene, different Corset parents",
  rescue_priority_review: "Priority rescue review",
  rescue_isolated_copy: "Isolated rescued copy",
  reviewer_nominated: "Reviewer nomination",
  candidate_trial: "Candidate alignment trial",
  below_min_taxa: "Below study taxon coverage",
  unassessed: "Coverage requires review"
};
function reasons(item) {
  const names = (item.issues || []).map(k => reasonNames[k] || readable(k));
  if (item.flags.length) names.push("Copy-dependent tree discordance");
  return names;
}
function showQueue() {
  const filter = $("filter").value,
    term = $("search").value.toLowerCase();
  const rows = queue.groups.filter(r => (filter === "all" || r.flagged === (filter === "exceptions")) && r.id.toLowerCase().includes(term));
  if(queue.live) return;
  $("queue").replaceChildren(...rows.map(r => {
    const b = node("button");
    b.className = r.id === group ? "current" : "";
    b.setAttribute("aria-current", r.id === group ? "true" : "false");
    b.append(node("strong", r.id), node("small", (reasons(r).join(" · ") || "Automatic baseline") + (r.reviewed ? " · edited" : "")));
    b.title = r.tree_status;
    b.disabled = ["waiting", "error"].includes(r.status);
    b.onclick = () => loadFamily(r.id).catch(notice);
    return b;
  }));
}
function renderReasons() {
  const item = inventory(), aligned = Object.keys(family.seqs);
  const included = aligned.filter(p => family.state.full?.[p]?.value !== "exclude");
  $("summary").textContent = [Object.keys(family.copies).length + " input transcripts", item.flagged_ids.length + (item.flagged_ids.length === 1 ? " flagged copy" : " flagged copies"), item.tree_status].join(" · ");
  $("routing").textContent = item.decision === "hold" ? "Held from tree inference" : item.flagged_ids.length ? "Flagged copies" : item.flagged ? "Family flagged for review" : "Automatic baseline";
  $("guidance").textContent = item.decision === "hold" ? readable(item.reason) : included.length + " of " + aligned.length + " aligned copies in the next full-family FASTA.";
  const panel = $("flags");
  panel.replaceChildren();
  const core = item.shared_core;
  if (core?.status === "warning") {
    const card = node("div");
    card.className = "flag-copy";
    card.append(node("h3", "Weak shared alignment core"),
      node("p", core.reasons.map(readable).join(" · ")),
      node("p", core.covered.length + " of " + core.copies + " copies cover the same guide window. This warning leaves the family eligible under its existing coverage rule."));
    if (core.outside.length) card.append(node("p", "Outside the window: " + core.outside.map(pretty).join(", ")));
    panel.append(card);
  } else if (core?.status === "unassessed") {
    panel.append(node("p", "Shared core unassessed. " + (core.detail || core.reasons.map(readable).join(" · "))));
  }
  for (const p of item.flagged_ids) {
    const card = node("div");
    card.className = "flag-copy";
    card.dataset.copy = p;
    card.append(node("h3", pretty(p)));
    const reasons = node("ul"), peers = new Set();
    const ends = family.terminal_intervals?.[p];
    if (ends?.length) {
      const button = node("button", "Inspect " + ends.map(e => e.side === "left" ? "5′" : "3′").join(" and ") + " coding end");
      button.onclick = () => { choose(p); $("terminalPanel").scrollIntoView({block: "start"}); };
      const item = node("li");
      item.append(button);
      reasons.append(item);
    }
    for (const row of family.exceptions.filter(row => row.protein_id === p)) {
      if (row.peer_id) {
        peers.add(row.peer_id);
        reasons.append(node("li", label(row.peer_id) + " shares " + row.overlap_aa + " aligned amino acids on reference protein " + row.reference_protein + "."));
      }
      if (row.evidence_note || !row.peer_id) reasons.append(node("li", row.evidence_note || readable(row.trigger)));
    }
    const ref = item.reference_loci, rare = ref?.flags[p];
    if (rare) {
      const locus = r => r.chrom + " " + r.gene;
      const counts = ref.recurrent.map(r => locus(r) + " (" + r.vouchers + "/" + ref.placed_vouchers + ")").join(", ");
      reasons.append(node("li", "Rare reference locus · " + locus(rare) + " occurs in 1 of " + ref.placed_vouchers + " confidently placed vouchers. Recurrent loci: " + counts + "."));
      if (rare.sample_at.length) reasons.append(node("li", "Other aligned copies from this voucher also map confidently to " + rare.sample_at.map(locus).join(", ") + "."));
    }
    if (screen()?.flags?.includes(p)) reasons.append(node("li", "Changing the representative introduces a conflicting split with at least " + screen().threshold + "% projected bootstrap support."));
    for (const row of family.rescue_screen || []) {
      if (row.protein_id !== p || !["priority_review", "isolated_copy"].includes(row.warning)) continue;
      const metric = (v, scale = 1) => v == null ? "unassessed" : (scale * v).toFixed(2);
      reasons.append(node("li", "Rescue screen · " + readable(row.warning) + " (" + row.alignment_role + "). Identity ratio " + metric(row.identity_ratio) + ", terminal branch ratio " + metric(row.branch_ratio) + ", GC3 difference " + metric(row.gc3_difference, 100) + " percentage points. Fit SHA-256 " + (row.tree_sha256 || "unassessed") + "."));
    }
    card.append(node("strong", "Why flagged"), reasons);
    const saved = family.state.full?.[p], hasRow = Object.hasOwn(family.seqs, p);
    const excluded = saved?.value === "exclude";
    const status = node("dl");
    status.className = "copy-outcome";
    const exportStatus = node("dd", !hasRow ? "Absent from reviewed alignment" : excluded ? "Excluded" : "Included");
    exportStatus.className = "status " + (!hasRow ? "outside" : excluded ? "excluded" : "included");
    const decisionText = !saved ? "No decision saved" :
      (excluded ? "Exclude" : "Include") + " · " + saved.reviewer + " · revision " + saved.revision;
    status.append(node("dt", "Next full-family FASTA"), exportStatus,
      node("dt", "Saved full-family decision"), node("dd", decisionText));
    if (saved) status.append(node("dt", "Reviewer’s reason"), node("dd", saved.reason));
    card.append(status);
    const actions = node("div");
    actions.className = "tools";
    for (const peer of peers.size ? peers : [""]) {
      const inspect = node("button", peer ? "Compare with " + label(peer) : "Inspect evidence");
      inspect.onclick = () => {
        choose(p, peer);
        $("codons").scrollIntoView({block: "start"});
      };
      actions.append(inspect);
    }
    if (hasRow) {
      const action = node("button", excluded ? "Include this copy again…" : "Exclude only this copy…");
      action.className = "copy-action";
      action.onclick = () => {
        $("scope").value = "full";
        choose(p);
        $("value").value = excluded ? "include" : "exclude";
        updateSaveLabel();
        $("decisions").scrollIntoView({block: "start"});
        $("reason").focus({preventScroll: true});
      };
      actions.append(action);
    }
    card.append(actions);
    panel.append(card);
  }
  const copyTriggers = new Set(["copy_assessment", "alignment_only_nomination", "overlapping_reference_span", "trinity_corset_disagreement"]);
  const familyIssues = family.exceptions.filter(row => !row.protein_id).flatMap(row => row.trigger.split(";")).filter(k => !copyTriggers.has(k));
  if (familyIssues.length) panel.append(node("p", familyIssues.map(k => reasonNames[k] || readable(k)).join(" · ")));
}

function updateSaveLabel() {
  $("save").textContent = $("scope").value === "full" && selected && Object.hasOwn(family.seqs, selected)
    ? ($("value").value === "exclude" ? "Save exclusion for this copy" : "Save inclusion for this copy")
    : "Save decision";
}
function leafNames(nodes, id) {
  const n = nodes[id];
  return n.children.length ? n.children.flatMap(c => leafNames(nodes, c)) : [n.label];
}
function edgeText(n, preview = false) {
  const parts = [preview ? "Preview edge" : "Gene-tree edge", n.length + " substitutions/site"];
  if (n.children.length && !preview) parts.push("SH-aLRT/UFBoot " + (n.label || "not reported"));
  return parts.join(" · ");
}
function originalParent() {
  const nodes = family.tree?.original || [],
    tip = nodes.find(n => !n.children.length && n.label === selected);
  const parent = tip && nodes.find(n => n.children.includes(tip.id));
  $("edge").textContent = parent ? "Terminal length " + tip.length + " substitutions/site. " + edgeText(parent) + ". Tips: " + leafNames(nodes, parent.id).map(pretty).join(", ") : "";
}
function renderTrees() {
  const t = family.tree,
    v = $("view").value,
    preview = v === "preview";
  $("treeBody").hidden = !t;
  $("expand").disabled = !t;
  $("treeStatus").textContent = inventory().tree_status + (t ? "" : " for this reviewed alignment. Reference and alignment evidence are available independently.");
  const genes = preview ? latestPreview?.preview : v === "rooted" ? t?.rooted || t?.original : t?.original;
  $("rootInfo").textContent = preview ? latestPreview ? "Pruned preview · " + (latestPreview.rooted ? "analyst-selected outgroup" : "unrooted") + " · fresh inference required for support" : "Choose membership and preview below." : (v === "rooted" && t?.root_scores ? "Minimal DLC · " + t.root_scores.tied_optima + " tied optimal edge(s). " : "") + "Branch labels show SH-aLRT / UFBoot. Click an edge for its length and descendant tips.";
  $("rootDetails").hidden = !t?.root_scores;
  const zoom = Number($("zoom").value);
  drawReviewTree($("gene"), genes, {
    title: "Gene tree",
    label: pretty,
    select: choose,
    highlight,
    zoom,
    lengths: $("layout").value === "length",
    support: !preview,
    columns: [{
      title: "Ref. chromosome",
      value: p => family.placements[p]?.chrom || "—"
    }, {
      title: "Genomic gene",
      value: referenceGene
    }, {
      title: "Protein hit",
      value: p => family.placements[p]?.protein || "—"
    }, {
      title: "Ref. coverage",
      value: p => percent(family.placements[p]?.protein_scov)
    }],
    edge: n => {
      $("edge").textContent = edgeText(n, preview) + ". Tips: " + leafNames(genes, n.id).map(pretty).join(", ");
    }
  });
  $("originalEdge").disabled = !selected || !t?.original.some(n => n.label === selected);
  if ($("speciesPanel").open) {
    const species = preview && latestPreview ? latestPreview.species : queue.species;
    drawReviewTree($("species"), species, {
      title: "Species tree",
      label: readable,
      zoom: 1,
      lengths: false,
      support: false,
      highlight: name => name === taxon(selected) ? "active" : name === taxon(pairId()) ? "peer" : "",
      edge: n => {
        $("speciesEdge").textContent = "Species edge · " + n.length + " · " + leafNames(species, n.id).map(readable).join(", ");
      }
    });
  }
}
function exclusion(p) {
  const events = family.exclusions?.[p] || [];
  // The detailed align-pre decision precedes a generic FASTA snapshot exclusion.
  const iso = events.find(e => e.stage === "isoform" && e.selected);
  if (iso) return "Alternative isoform · align-pre selected " + label(iso.selected);
  const overlap = events.find(e => e.stage === "min_overlap" && e.observed != null && e.threshold != null && e.partner);
  if (overlap) return "Filtered in align-post · " + overlap.observed + " shared nucleotide sites with " + pretty(overlap.partner) + " (minimum " + overlap.threshold + ")";
  const event = events.find(e => !e.after_artifact) || events[0];
  if (event) return "Filtered at " + readable(event.stage) +
    (event.reason && event.reason !== event.stage ? " · " + readable(event.reason) : "");
  if (family.copies[p]?.pretrim_status === "excluded") return "Filtered in align-pre · reason unavailable";
  if (family.copies[p]?.baseline_status === "excluded") return "Filtered upstream · reason unavailable";
  if (family.family.decision === "hold") return "Family held · " + family.family.reason;
  return "Outside reviewed alignment";
}
function membership(p) {
  if (!Object.hasOwn(family.seqs, p)) return ["outside", exclusion(p)];
  if ($("scope").value === "selection") {
    const state = family.state.selection?.[p]?.value || "unassessed";
    return [state === "eligible" ? "included" : state === "ineligible" ? "excluded" : "undecided", "Codon: " + state];
  }
  if ($("scope").value === "lineage") return pendingMembers.has(p) ? ["included", "Lineage member"] : ["outside", "Outside lineage"];
  const excluded = family.state.full?.[p]?.value === "exclude" ||
    family.state.sample?.[family.copies?.[p]?.taxon]?.value === "exclude";
  return excluded ? ["excluded", "Excluded from full-family tree inference"] : ["included", "In full-family alignment"];
}
function memberTag(p) {
  const [cls, text] = membership(p),
    tag = node("span", text);
  tag.className = "status " + cls;
  return tag;
}
function renderPlacements() {
  const mode = $("placementSort").value,
    records = family.placements;
  const val = p => mode === "taxon" ? taxon(p) : mode === "gene" ? records[p]?.genomic_genes : records[p]?.chrom;
  const ids = Object.keys(family.copies).sort((a, b) => {
    if (mode === "coverage") {
      const fraction = p => records[p]?.protein_scov ? Number(records[p].protein_scov) : -1;
      return fraction(b) - fraction(a) || a.localeCompare(b);
    }
    const x = val(a) || "",
      y = val(b) || "";
    return Number(!x) - Number(!y) || x.localeCompare(y, undefined, {
      numeric: true
    }) || a.localeCompare(b);
  });
  const t = node("table"),
    head = t.createTHead().insertRow(),
    body = t.createTBody();
  for (const s of ["Taxon / transcript", "Current scope / exclusion reason", "Chromosome", "Genomic gene", "Protein hit", "Ref. protein coverage", "Placement result"]) head.append(node("th", s));
  for (const p of ids) {
    const r = records[p],
      tr = body.insertRow(),
      button = node("button", pretty(p));
    button.className = "copy-label " + membership(p)[0];
    button.onclick = () => choose(p);
    tr.dataset.copy = p;
    tr.insertCell().append(button);
    tr.insertCell().append(memberTag(p));
    for (const s of [r?.chrom, referenceGene(p), r?.protein, percent(r?.protein_scov), r ? readable(r.disposition) : "No placement record"]) tr.insertCell().textContent = s || "—";
    tr.className = highlight(p);
  }
  $("placement").replaceChildren(t);
}
function familyReference() {
  const ref = queue.reference_meta || {};
  return [readable(queue.reference), ref.specimen_id, ref.assembly_release].filter(Boolean).join(" · ");
}
function inspectIsoformPair(origin, event) {
  choose(event.selected, "", origin);
  const panel = $("isoformComparison");
  panel.focus({preventScroll: true});
  panel.scrollIntoView({block: "center"});
}
function renderIsoformPair() {
  const panel = $("isoformComparison");
  panel.replaceChildren();
  const event = family.exclusions?.[isoformOrigin]?.find(e => e.stage === "isoform" && e.selected === selected);
  panel.hidden = !event;
  if (!event) return;
  panel.append(node("h3", "Isoform choice in align-pre"),
    node("p", pretty(isoformOrigin) + " → " + pretty(selected)),
    node("p", Object.hasOwn(family.seqs, selected) ? "The representative has a row in the reviewed alignment." : "The representative was selected in align-pre and is absent from the reviewed alignment."));
  const entries = [event.scores, event.selected_scores];
  const keys = ["passed", "initial_length", "bp_trim_informative", "homology_internal", "bp_kept"];
  if (entries.every(s => s && keys.every(k => s[k] != null))) {
    const rows = entries.map((s, i) => ({
      transcript: label(i ? selected : isoformOrigin), role: i ? "Representative" : "Alternative",
      passed: s.passed, homologous_informative_bp: Math.max(0, s.initial_length - s.bp_trim_informative) * s.homology_internal,
      internal_homology: s.homology_internal, informative_bp: Math.max(0, s.initial_length - s.bp_trim_informative), kept_bp: s.bp_kept
    }));
    const fields = Object.keys(rows[0]).slice(2);
    const difference = fields.find(k => rows[0][k] !== rows[1][k]);
    panel.append(node("p", difference
      ? "First ranking criterion that differed: " + readable(difference) + "."
      : "The ranking scores tied. Align-pre used the transcript identifier as its final tie-breaker."));
    const detail = node("div");
    table(detail, rows);
    panel.append(detail);
  }
  const back = node("button", "Return to alternative isoform");
  back.onclick = () => {
    choose(event.sequence_id);
    $("transcriptStatus").scrollIntoView({block: "center"});
    $("transcriptStatus").querySelector("button")?.focus({preventScroll: true});
  };
  panel.append(back);
}
function renderTerminals(pid) {
  const host = $("terminalEvidence"), all = family.terminal_intervals;
  host.replaceChildren();
  if (!all) {
    host.textContent = "Unassessed · this family has no archived homolog-block terminal screen.";
    return;
  }
  const entries = pid ? [[pid, all[pid] || []]] : Object.entries(all);
  const rows = entries.flatMap(([copy, spans]) => spans.map(span => ({copy, span})));
  if (!rows.length) {
    host.textContent = pid ? "No terminal warning recorded for this copy." : "No terminal warnings recorded for this family.";
    return;
  }
  host.append(node("p", "Positions refer to the original CDS, numbered from 1 and including both ends. Select a copy to inspect the evidence for its coding end."));
  for (const {copy, span} of rows) {
    const card = node("div");
    card.className = "flag-copy";
    const title = (span.side === "left" ? "5′" : "3′") + " · bases " + (span.start + 1) + "–" + span.end;
    if (!pid) {
      const b = node("button", pretty(copy) + " · " + title);
      b.onclick = () => { choose(copy); $("terminalPanel").scrollIntoView({block:"start"}); };
      card.append(b);
    } else card.append(node("h4", title));
    const reason = span.reason ? readable(span.reason) : "Below peer homology coverage";
    card.append(node("p", reason + (span.proposal ? " · proposed trim at bases " + (span.proposal[0]+1) + "–" + span.proposal[1] : "")));
    if (pid) {
      const c = span.coding, ref = span.reference, sj = span.splice, own = span.genome;
      const details = node("dl");
      const line = (label, value) => details.append(node("dt", label), node("dd", value));
      line("Original CDS (standard genetic code)", c ? "First triplet " + c.first + " · last triplet " + (c.last || "incomplete") + ". In-frame stops in or within 6 nt of the interval: " + (c.stops.map(([i,s]) => s + " at " + (i+1)).join(", ") || "none") + ". ATG within 6 nt of the core boundary: " + (c.boundary_starts.map(i => i+1).join(", ") || "none") + "." : "Unassessed · original CDS unavailable.");
      line("Same-sample genome", own?.status === "verified_genomic_sequence" ? own.model + " · " + own.contig + " (" + own.strand + ") · " + own.segments.map(([a,b]) => (a+1)+"–"+b).join(", ") : "Unassessed" + (own?.reason ? " · " + readable(own.reason) : ""));
      const junction = sj.intron ? sj.contig + " (" + sj.strand + ") " + (sj.intron[0]+1) + "–" + sj.intron[1] + " · " : "";
      line("Terminal exon splice junction", junction + (sj.status === "assessed" ? sj.unique_reads + " uniquely mapped reads across " + sj.libraries.filter(l => l.unique_reads > 0).length + " of " + sj.libraries.length + " libraries." : "Unassessed · " + sj.reason + "."));
      line("External protein reference", ref ? ref.taxon + " · " + ref.covered_nt + " of " + (span.end-span.start) + " interval bases covered." + (ref.supporting.length ? " Supporting hits: " + ref.supporting.join(", ") + "." : "") + (ref.partial?.length ? " Partial or weak hits: " + ref.partial.join(", ") + "." : "") + (ref.ending.length ? " Hits ending at the core or skipping this interval: " + ref.ending.join(", ") + "." : "") : "Unassessed · no reference search recorded.");
      card.append(details);
      if (sj.libraries) {
        const fold = node("details"), counts = node("div");
        fold.append(node("summary","RNA counts by library"), counts);
        table(counts,sj.libraries,["library","unique_reads","multimapping_reads","max_overhang"]);
        card.append(fold);
      }
    }
    host.append(card);
  }
}

function renderEvidence() {
  const p = selected,
    v = family.placements[p],
    seq = family.seqs[p],
    hasSelection = Boolean(p);
  renderIsoformPair();
  renderTerminals(p);
  $("ref").textContent = (familyReference() || "Reference unspecified") + " · " + Object.keys(family.placements).length + " placement records for " + Object.keys(family.copies).length + " input transcripts";
  $("placementFocus").hidden = !hasSelection;
  $("sequenceFocus").hidden = !hasSelection;
  if (hasSelection) {
    $("placementTitle").textContent = pretty(p);
    if (v) table($("coords"), [v], ["chrom", "gstart", "gend", "strand", "mapq", "genomic_genes", "protein", "near_loci", "protein_identity", "disposition"]);else $("coords").textContent = "No reference placement record for this transcript.";
    table($("hits"), family.hits[p], undefined, "No archived protein hits for this transcript.");
    const evidence = {
      ...family.markers[p]
    };
    if (family.exclusions?.[p]?.length) evidence["Baseline filtering events"] = family.exclusions[p];
    const decision = $("transcriptStatus");
    decision.replaceChildren(memberTag(p));
    const iso = family.exclusions?.[p]?.find(e => e.stage === "isoform" && family.copies[e.selected]);
    if (iso) {
      const inspect = node("button", "Inspect selected isoform");
      inspect.onclick = () => inspectIsoformPair(p, iso);
      decision.append(inspect);
    }
    if (seq) evidence["Reviewed alignment"] = {
      path: family.family.selected_source,
      ambiguous_N_columns: Array.from(seq, (c, i) => c === "N" ? i + 1 : null).filter(Boolean),
      frameshift_marker_columns: Array.from(seq, (c, i) => c === "!" ? i + 1 : null).filter(Boolean)
    };
    $("markers").replaceChildren(node("pre", Object.keys(evidence).length ? JSON.stringify(evidence, null, 2) : "No marker evidence supplied."));
  }
  const trials = (screen()?.lineages || []).flatMap((lineage, i) => lineage.trials.map((t, j) => ({
    lineage: i + 1,
    choice: j + 1,
    representatives: t.picks.map(pretty).join(" · "),
    agreement: t.matches + "/" + t.possible,
    conflicts: t.conflicts,
    enumerated: lineage.trials.length + "/" + lineage.total,
    incomplete: lineage.incomplete,
    includes: p && t.picks.includes(p)
  })));
  if (trials.length) {
    table($("allTrials"), trials, ["lineage", "choice", "representatives", "agreement", "conflicts", "enumerated", "incomplete"]);
    if (p) table($("trials"), trials.filter(t => t.includes), ["lineage", "choice", "agreement", "conflicts"]);else $("trials").textContent = "Select a transcript to see its matched comparisons.";
  } else {
    $("allTrials").textContent = $("trials").textContent = "No matched representative comparisons available for this family.";
  }
}
async function loadArchive() {
  if (!$("sequenceDetails").open || !selected) return;
  const id = group,
    p = selected;
  $("sequenceSource").textContent = "Reading the archived sequence…";
  $("archiveSeq").textContent = "";
  try {
    const r = await api("sequence", {
      family: id,
      transcript: p
    });
    if (id !== group || p !== selected) return;
    $("sequenceSource").textContent = [r.stage, r.path, r.sha256].filter(Boolean).join(" · ");
    $("archiveSeq").textContent = r.sequence ? ">" + r.header + "\n" + r.sequence : "";
  } catch (error) {
    if (id === group && p === selected) $("sequenceSource").textContent = error.message;
  }
}
function choose(pid = "", peer = "", origin = null) {
  isoformOrigin = origin;
  selected = pid;
  $("copy").value = pid;
  const optionsForPeer = Object.keys(family.seqs).filter(p => p !== pid);
  options($("peer"), [["", "Choose a comparison transcript"], ...optionsForPeer.map(p => [p, pretty(p)])], peer);
  $("clear").disabled = !pid;
  $("sequenceDetails").open = false;
  $("archiveSeq").textContent = "";
  $("reason").value = "";
  $("edge").textContent = "";
  $("speciesEdge").textContent = "";
  clearPreview();
  scopeValues();
  renderTrees();
  renderEvidence();
  renderPlacements();
  renderAlignment();
}
let nucleotideObserver;
function colorWindow(element, seq) {
  for (let i = 0; i < seq.length; i += 3) {
    const codon = node("span");
    codon.className = "codon";
    for (const c of seq.slice(i, i + 3)) {
      const base = node("span", c);
      base.className = "base " + baseClass(c);
      codon.append(base);
    }
    element.append(codon);
  }
}
function alignmentRuler(codonCount) {
  const ruler = node("div"),
    label = node("span", "Codon position"),
    track = node("span"),
    scale = node("span");
  ruler.className = "aln-row aln-ruler";
  label.className = "aln-ruler-label";
  track.className = "bases";
  scale.className = "aln-scale";
  scale.style.width = "calc(var(--codon-width) * " + codonCount + ")";
  for (let position = 1; position <= codonCount; position = position === 1 ? 10 : position + 10) {
    const tick = node("span");
    tick.append(node("span", position));
    tick.className = "aln-tick";
    tick.style.left = "calc(var(--codon-width) * " + (position - 1) + ")";
    scale.append(tick);
  }
  track.append(scale);
  ruler.append(label, track);
  return ruler;
}
function renderAlignment() {
  const peer = pairId(),
    a = family.seqs[selected],
    b = family.seqs[peer];
  $("pairPanel").hidden = !a;
  if (a && b) {
    let shared = 0,
      diff = 0,
      g1 = 0,
      g2 = 0;
    for (let i = 0; i < a.length; i++) {
      if ("ACGT".includes(a[i]) && "ACGT".includes(b[i])) {
        shared++;
        diff += a[i] !== b[i];
      }
      g1 += a[i] === "-";
      g2 += b[i] === "-";
    }
    $("pair").textContent = shared + " shared callable bases · " + diff + " differing bases · gaps (selected / compared) " + g1 + " / " + g2 + " · " + a.length + " columns";
  } else $("pair").textContent = "Choose a second transcript to compare callable bases, differences and gaps.";
  const ids = Object.keys(family.seqs),
    width = ids.length ? family.seqs[ids[0]].length : 0,
    codonCount = Math.ceil(width / 3),
    rows = document.createDocumentFragment(),
    membershipColors = new Map(),
    alignment = $("alignment");
  $("alnHelp").textContent = selected && !a ? pretty(selected) + " · " + exclusion(selected) + ". Its archived sequence is available below when preserved." : ids.length + " reviewed sequences · " + codonCount + " codons";
  nucleotideObserver?.disconnect();
  // Fixed-width blocks preserve the full scroll range while glyphs are mounted
  // only near the viewport, even for alignments with hundreds of sequences.
  nucleotideObserver = new IntersectionObserver(entries => {
    for (const {target: block, isIntersecting} of entries) {
      if (!block.isConnected) continue;
      if (isIntersecting && !block.hasChildNodes()) {
        const seq = family.seqs[block.closest(".aln-row").dataset.copy],
          start = Number(block.dataset.start);
        colorWindow(block, seq.slice(start, start + alignmentBlockCodons * 3));
      } else if (!isIntersecting) {
        block.replaceChildren();
      }
    }
  }, {
    root: alignment,
    rootMargin: "120px 270px"
  });
  if (codonCount) rows.append(alignmentRuler(codonCount));
  for (const pid of ids.sort((a, b) => rank(a) - rank(b))) {
    const row = node("div"),
      name = pretty(pid),
      btn = node("button", name),
      nt = node("span"),
      [color, status] = membership(pid);
    row.className = "aln-row " + highlight(pid);
    row.dataset.copy = pid;
    membershipColors.set(color, status);
    btn.className = "aln-name copy-label " + color;
    btn.title = name + " · " + status;
    btn.setAttribute("aria-label", btn.title);
    btn.setAttribute("aria-pressed", String(pid === selected));
    btn.onclick = () => {
      const deselect = pid === selected;
      choose(deselect ? "" : pid);
      const focusTarget = deselect ? alignment : alignment.querySelector(".aln-row.active .aln-name");
      focusTarget?.focus({preventScroll: true});
    };
    nt.className = "bases";
    for (let start = 0; start < codonCount; start += alignmentBlockCodons) {
      const block = node("span");
      block.className = "aln-block";
      block.dataset.start = start * 3;
      const count = Math.min(alignmentBlockCodons, codonCount - start);
      block.style.width = "calc(var(--codon-width) * " + count + ")";
      nt.append(block);
      nucleotideObserver.observe(block);
    }
    row.append(btn, nt);
    rows.append(row);
  }
  $("membershipLegend").replaceChildren(...Array.from(membershipColors, ([color, status]) => {
    const key = node("span", status);
    key.className = "copy-label " + color;
    return key;
  }));
  alignment.replaceChildren(rows);
  function rank(p) {
    return p === selected ? -2 : p === peer ? -1 : 0;
  }
}
function baseClass(c) {
  if ("ACGT".includes(c)) return "nt-" + c;
  return c === "-" ? "gap" : c === "!" ? "frameshift" : "ambiguous";
}
function refreshRoot(old) {
  options($("root"), [["", "Unrooted"], ...[...pendingMembers].filter(p => family.copies[p].taxon === queue.outgroup).map(p => [p, pretty(p)])], old);
}
function clearPreview() {
  latestPreview = null;
  $("previewStatus").textContent = "";
  if ($("view").value === "preview") {
    $("view").value = "original";
    renderTrees();
  }
}
function members(list, root, refresh = true) {
  clearPreview();
  pendingMembers = new Set(list);
  $("members").replaceChildren(...Object.keys(family.seqs).sort().map(pid => {
    const lab = node("label"),
      box = node("input");
    box.type = "checkbox";
    box.checked = pendingMembers.has(pid);
    box.onchange = () => {
      clearPreview();
      if (box.checked) pendingMembers.add(pid);else pendingMembers.delete(pid);
      refreshRoot($("root").value);
      scopeValues();
      renderAlignment();
      renderPlacements();
    };
    lab.append(box, document.createTextNode(pretty(pid)));
    return lab;
  }));
  refreshRoot(root);
  if (refresh) {
    scopeValues();
    renderAlignment();
    renderPlacements();
  }
}
function exclusionControls() {
  const sample = family.seqs[selected] && family.copies[selected].taxon;
  $("sampleExclusion").hidden = !queue.live || !sample;
  if (sample) {
    const excluded = family.state.sample?.[sample]?.value === "exclude";
    $("excludeSample").textContent = (excluded ? "Restore " : "Exclude ") + sample + " in this locus";
  }
  $("codonExclusions").hidden = !queue.live || !Object.keys(family.seqs).length;
  $("excludedCodonRanges").replaceChildren(...Object.entries(family.state.codons || {}).map(([range, choice]) => {
    const item = node("li");
    const restore = node("button", "Restore");
    restore.setAttribute("aria-label", "Restore codons " + range);
    restore.onclick = () => saveExclusion("codons", range, "include", "Restore codons " + range).catch(notice);
    item.append(document.createTextNode(range + " · " + choice.reason + " "), restore);
    return item;
  }));
}
async function saveExclusion(scope, target, value, reason) {
  if (!reason.trim()) throw Error("Enter a reason for the exclusion decision.");
  const id = group, pid = selected;
  await api("decision", {
    revision: family.revision,
    evidence: family.evidence,
    decision: {family: id, scope, target, value, reason}
  });
  queue = await api("queue");
  drawLive();
  await loadFamily(id, pid);
  notice("Tree inference exclusions updated.");
}
$("excludeSample").onclick = () => {
  const sample = family.copies[selected].taxon;
  const restore = family.state.sample?.[sample]?.value === "exclude";
  saveExclusion("sample", sample, restore ? "include" : "exclude",
    $("sampleExclusionReason").value).catch(notice);
};
$("excludeCodons").onclick = () => saveExclusion(
  "codons", $("codonRangeEdit").value.trim().replace(/\s*[–-]\s*/, "-"), "exclude",
  $("codonExclusionReason").value
).catch(notice);

function scopeValues() {
  exclusionControls();
  const scope = $("scope").value,
    v = family.state[scope]?.[selected];
  $("valueLabel").hidden = scope === "lineage";
  $("lineage").hidden = scope !== "lineage";
  const hasCopy = Boolean(family.seqs[selected]);
  $("value").disabled = !hasCopy;
  $("preview").disabled = !family.tree || scope === "lineage" && !pendingMembers.size;
  $("save").disabled = scope === "lineage" ? !pendingMembers.size : !hasCopy;
  $("prior").textContent = scope === "lineage" ? "Choose at most one transcript per taxon. The alignment labels show your draft lineage membership." : !selected ? "Select an aligned transcript to make a copy decision." : !hasCopy ? exclusion(selected) + ". This transcript has no row in the reviewed alignment." : v ? "Saved by " + v.reviewer + " · " + v.value + " · " + v.reason : scope === "selection" ? "Codon eligibility unassessed." : "Full-family membership follows the reviewed alignment.";
  if (selected && scope !== "lineage") $("prior").prepend(node("strong", pretty(selected) + " · "));
  const values = scope === "full" ? ["include", "exclude"] : ["unassessed", "eligible", "ineligible"];
  options($("value"), hasCopy ? values.map(x => [x, x]) : [["", "Select an aligned transcript"]], v?.value);
  updateSaveLabel();
}
function decision() {
  const scope = $("scope").value;
  return {
    family: group,
    scope,
    target: scope === "lineage" ? $("name").value : selected,
    value: scope === "lineage" ? {
      members: [...pendingMembers],
      root: $("root").value || null
    } : $("value").value,
    reason: $("reason").value
  };
}
async function preview() {
  if (!family.tree) throw Error("This family has no gene tree to preview.");
  const stamp = loadSequence,
    ev = decision();
  let tips,
    root = null;
  if (ev.scope === "lineage") {
    tips = ev.value.members;
    root = ev.value.root;
  } else {
    tips = Object.keys(family.seqs).filter(p => {
      const v = p === selected ? ev.value : family.state[ev.scope]?.[p]?.value;
      return ev.scope === "full" ? v !== "exclude" : v === "eligible";
    });
  }
  const result = await api("preview", {
    family: group,
    members: tips,
    root
  });
  if (stamp !== loadSequence) return;
  latestPreview = result;
  $("view").value = "preview";
  renderTrees();
  $("previewStatus").textContent = tips.length + " tips · preview only";
}
async function loadFamily(id, preferred) {
  const seq = ++loadSequence,
    next = await api("family/" + encodeURIComponent(id));
  if (seq !== loadSequence) return;
  family = next;
  group = id;
  latestPreview = null;
  $("previewStatus").textContent = "";
  $("reason").value = "";
  $("sampleExclusionReason").value = "";
  $("codonExclusionReason").value = "";
  $("codonRangeEdit").value = "";
  $("family").hidden = false;
  $("contents").hidden = false;
  $("title").textContent = id;
  $("treeHeading").textContent = id + " · Gene tree";
  selected = "";
  if (queue.live) {
    $("reviewDetail").hidden=false;
    if(family.overview) Object.assign(inventory(),family.overview);
    $("familyGate").hidden = false;
    $("gateReason").value = "";
    gateStatus();
  }
  $("alignment").scrollTo(0, 0);
  $("scope").value = "full";
  $("speciesPanel").open = false;
  $("notice").textContent = "";
  renderReasons();
  $("outgroup").textContent = queue.species ? "Outgroup · " + (queue.outgroup || "unspecified") : "No species tree supplied.";
  if (!queue.species) $("species").replaceChildren();
  options($("copy"), [["", "Family overview — no transcript selected"], ...Object.keys(family.copies).map(p => [p, pretty(p) + (inventory().flagged_ids.includes(p) ? " · flagged" : "") + (family.seqs[p] ? "" : " · " + exclusion(p))])]);
  $("view").options[0].disabled = !family.tree?.rooted;
  $("view").value = family.tree?.rooted ? "rooted" : "original";
  table($("scores"), family.tree?.root_scores?.edges, ["side", "cost", "optimal", "displayed"]);
  const historyRows = family.history.map(row => ({
    ...row,
    target: row.scope === "inference" ? "Family" : row.scope === "lineage" ? row.target : pretty(row.target),
    value: JSON.parse(row.value)
  }));
  table($("history"), historyRows, ["revision", "reviewer", "utc", "scope", "target", "value", "reason"], "No decisions saved for this family.");
  const models = family.rescue_models || [];
  $("rescuePanel").hidden = !models.length;
  table($("rescueModels"), models.map(m => {
    const h = m.family_homology, p = m.genomic_placement;
    return {
      target: m.taxon, model: m.kind + " " + m.model,
      native_gene: m.parent_gene || "Unassessed",
      family_homology: h.shared_codons == null ? "Unassessed · " + readable(h.trial_status) :
        (h.retained ? "Retained" : "Excluded from trial alignment") + " · " + h.shared_codons + " shared codons of " + h.alignment_codons + " columns" +
        (h.in_source_frame == null ? "" : " (" + h.in_source_frame + " in source frame)"),
      genomic_placement: ({
        supported: "Neighborhood-supported copy",
        insufficient_flank_evidence: h.status === "shared_codons_observed"
          ? "Insufficient flank evidence · retain as a homology candidate"
          : "Insufficient flank evidence · no flanking pair defines an interval",
        placement_conflict: "Placement conflict · candidate lies outside all resolved intervals",
      })[p.status] || readable(p.status) + " · " + readable(p.reason),
      brackets: p.tested == null ? "—" : p.resolved + "/" + p.tested + " resolved; " + p.gapped + " contain gaps",
      candidate_interval: m.contig + " (" + m.strand + ") " + m.exons.map(([a,b]) => (a+1) + "–" + b).join(", ")
    };
  }), undefined, "No saved candidate alignment comparisons.");
  const evidenceRows = family.exceptions.map(row => ({
    applies_to: row.protein_id ? pretty(row.protein_id) : "Whole family",
    trigger: readable(row.trigger),
    evidence_note: row.evidence_note || (!row.protein_id && row.trigger.split(";").includes("copy_assessment") ? "A transcript in this family was nominated for review." : "—"),
    evidence: row.evidence || "—"
  }));
  table($("exceptions"), evidenceRows, ["applies_to", "trigger", "evidence_note", "evidence"], "No worksheet exceptions for this family.");
  options($("saved"), [["", "New lineage"], ...Object.keys(family.state.lineage || {}).map(n => [n, n])]);
  $("name").value = "";
  const trials = (screen()?.lineages || []).flatMap((l, i) => l.trials.map((t, j) => [JSON.stringify(t.picks), "Lineage " + (i + 1) + " · choice " + (j + 1) + " · " + t.matches + "/" + t.possible + " splits"]));
  options($("combo"), [["", "Choose representatives"], ...trials]);
  members([], null, false);
  choose(preferred || "");
  const url = new URL(location.href);
  url.searchParams.set("family", id);
  history.replaceState(null, "", url);
  showQueue();
}
$("copy").onchange = () => choose($("copy").value);
$("peer").onchange = () => {
  renderAlignment();
  renderPlacements();
  renderTrees();
};
$("clear").onclick = () => choose();
$("sequenceDetails").ontoggle = loadArchive;
$("placementSort").onchange = renderPlacements;
$("layout").onchange = $("zoom").onchange = renderTrees;
$("speciesPanel").ontoggle = () => {
  if (family) renderTrees();
};
$("expand").onclick = async () => {
  try {
    if (document.fullscreenElement) await document.exitFullscreen();else await $("treePanel").requestFullscreen();
  } catch (error) {
    notice(error);
  }
};
document.addEventListener("fullscreenchange", () => {
  $("expand").textContent = document.fullscreenElement ? "Exit full screen" : "Full screen";
  if (family) renderTrees();
});
let lastWidth = 0;
new ResizeObserver(entries => {
  const width = entries[0].contentRect.width;
  if (width > 0 && width !== lastWidth && family) {
    lastWidth = width;
    renderTrees();
  }
}).observe($("gene"));
for (const [c, description] of [["A", "A"], ["C", "C"], ["G", "G"], ["T", "T"], ["N", "N · ambiguous"], ["-", "– · gap"], ["!", "! · MACSE marker"]]) {
  const key = node("span", description);
  key.className = "legend-key " + baseClass(c);
  $("baseLegend").append(key);
}
$("filter").onchange = showQueue;
$("search").oninput = showQueue;
$("scope").onchange = () => {
  clearPreview();
  scopeValues();
  renderAlignment();
  renderPlacements();
};
$("root").onchange = clearPreview;
$("value").onchange = () => { clearPreview(); updateSaveLabel(); };
$("view").onchange = renderTrees;
$("originalEdge").onclick = originalParent;
$("combo").onchange = () => {
  if ($("combo").value) members(JSON.parse($("combo").value), null);
};
$("saved").onchange = () => {
  const n = $("saved").value,
    item = family.state.lineage?.[n]?.value;
  $("name").value = n;
  members(item?.members || [], item?.root);
};
$("preview").onclick = () => preview().catch(notice);
$("save").onclick = async () => {
  try {
    const id = group,
      pid = selected;
    await api("decision", {
      revision: family.revision,
      evidence: family.evidence || queue.evidence,
      decision: decision()
    });
    queue = await api("queue");
    if(queue.live) drawLive();
    await loadFamily(id, pid);
    notice("Decision saved at revision " + queue.revision + ".");
  } catch (e) {
    notice(e);
  }
};
let page = 0;
function showBatch(batch){
  if(!batch) return;
  $("published").hidden=false;
  $("published").textContent=batch.families+" families published. Run on the server:\n"+batch.command;
}
function gateStatus() {
  const item = inventory();
  if (!item) return;
  const held = family.state.inference?.family?.value === "hold";
  $("gateButton").textContent = held ? "Restore baseline decision" : "Hold from inference";
  $("gateButton").disabled = !held && item.decision !== "baseline";
  $("gateStatus").textContent = (item.decision === "baseline" ? "Ready for inference" : "Held") + " · " + readable(item.reason);
}
const stageLabel = state => ({awaiting: "Awaiting", running: "Running", completed: "Completed", timeout: "Timed out", failed: "Failed", error: "Error"})[state] || readable(state);
const reviewable = row => row && !["waiting", "error"].includes(row.status);
let pendingId = "";

function describePending(row) {
  const status = $("liveRowStatus");
  status.hidden = !row;
  if (!row) return;
  const message = reviewable(row) ? "Alignment available. Select the row to inspect it."
    : row.status === "error" ? row.reason
    : row.aligned === "running" ? "Alignment running. Sequence counts will appear when it finishes."
    : row.aligned === "completed" ? "Alignment completed. Loading its review data."
    : "Awaiting alignment.";
  status.textContent = row.id + " · " + message;
}

async function openLiveRow(row, panel) {
  pendingId = reviewable(row) ? "" : row.id;
  const url = new URL(location.href);
  url.searchParams.set("family", row.id);
  url.hash = panel === "treePanel" ? panel : "";
  history.replaceState(null, "", url);
  describePending(pendingId ? row : null);
  if (pendingId) {
    ++loadSequence;
    group = family = null;
    $("reviewDetail").hidden = true;
    $("liveRowStatus").scrollIntoView({block: "nearest"});
    return;
  }
  try {
    await loadFamily(row.id);
    if (group !== row.id) return;
    $(panel).scrollIntoView({block: "start"});
    if (panel === "treePanel") $("treeHeading").focus({preventScroll: true});
  } catch (e) { notice(e); }
}
function drawLive() {
  const all = queue.groups, count = mode => all.filter(r => r.decision===mode).length;
  $("liveProject").hidden = false;
  $("reviewDetail").hidden=!group;
  if(queue.publications.length){
    const old=$("batches").value, batches=queue.publications;
    $("batchLabel").hidden=false;
    options($("batches"),batches.map(b=>[b.name,b.name+" · "+b.families+" families"]),old || batches.at(-1).name);
    showBatch(batches.find(b=>b.name===$("batches").value));
  }
  const awaiting = all.filter(r => r.aligned === "awaiting").length;
  const running = all.filter(r => r.aligned === "running").length;
  $("liveCounts").textContent = count("baseline")+" ready for inference · "+count("hold")+" held · "+awaiting+" awaiting alignment · "+running+" aligning · "+all.filter(r=>r.tree==="available").length+" with trees";
  $("publishTrees").disabled = !count("baseline");
  const filter = $("liveFilter").value, term = $("liveSearch").value.toLowerCase();
  const rows = all.filter(r => (filter === "all" || filter === r.decision || filter === r.aligned || filter === "tree" && r.tree === "available" || filter === "terminal" && r.issues.includes("disputed_terminal_interval") || filter === "weak_core" && r.shared_core?.status === "warning") && r.id.toLowerCase().includes(term));
  page = Math.max(0, Math.min(page, Math.ceil(rows.length / 50) - 1));
  const t = node("table"), header = t.createTHead().insertRow(), body = t.createTBody();
  for (const name of ["Family", "Aligned", "Taxa", "Sequences", "Flagged", "Unflagged", "NT columns", "Informative sites", "Gene tree"]) {
    const th = node("th", name);
    th.scope = "col";
    header.append(th);
  }
  const previousFocus = document.activeElement?.dataset.liveAction;
  let restoreFocus;
  for (const row of rows.slice(page * 50, page * 50 + 50)) {
    const tr = body.insertRow(), familyButton = node("button", row.id);
    familyButton.dataset.liveAction = row.id;
    if (previousFocus === row.id) restoreFocus = familyButton;
    tr.insertCell().append(familyButton);
    tr.onclick = () => openLiveRow(row, "family");
    const statusCell = tr.insertCell();
    statusCell.textContent = stageLabel(row.aligned);
    statusCell.title = readable(row.reason);
    if (row.shared_core?.status === "warning") {
      const advisory = node("small", " · Weak shared core");
      advisory.title = row.shared_core.reasons.map(readable).join(" · ");
      statusCell.append(advisory);
    } else if (row.shared_core?.status === "unassessed") {
      statusCell.append(node("small", " · Shared core unassessed"));
    }
    if (row.issues.includes("disputed_terminal_interval")) statusCell.append(node("small", " · Disputed coding end"));
    const counted = ["completed", "rejected"].includes(row.status);
    for (const value of [row.taxa, row.copies, row.flagged_sequences, row.unflagged_sequences, row.columns, row.informative]) {
      tr.insertCell().textContent = counted ? value : "—";
    }
    const treeCell = tr.insertCell();
    treeCell.title = row.tree_status;
    if (row.tree === "available" && reviewable(row)) {
      const viewTree = node("button", "Completed");
      viewTree.setAttribute("aria-label", "View tree for "+row.id);
      viewTree.dataset.liveAction = row.id + "-tree";
      if (previousFocus === viewTree.dataset.liveAction) restoreFocus = viewTree;
      viewTree.onclick = event => { event.stopPropagation(); openLiveRow(row, "treePanel"); };
      treeCell.append(viewTree);
    } else treeCell.textContent = stageLabel(row.tree_progress);
  }
  $("liveRows").replaceChildren(t);
  restoreFocus?.focus({preventScroll: true});
  describePending(all.find(r => r.id === pendingId));
  $("pages").hidden=rows.length<=50;
  $("pageNumber").textContent="Page "+(page+1)+" of "+Math.ceil(rows.length/50);
  $("prevPage").disabled=page===0;
  $("nextPage").disabled=(page+1)*50>=rows.length;
}
let refreshing=false;
async function refreshLive(){
  if(refreshing) return;
  refreshing=true;
  try{
    const next=await api("queue"), prior=group && inventory();
    queue=next; drawLive(); showQueue();
    if(group && family){
      const item=inventory();
      if(item && prior && item.signature!==prior.signature){
        // Refresh the tree without discarding a reviewer's text or selected copy.
        const id=group, revision=loadSequence, nextFamily=await api("family/"+encodeURIComponent(id));
        if(id===group && revision===loadSequence){
          if (nextFamily.family.sha256 !== family.family.sha256) {
            notice("This alignment changed. Reopen the family to inspect the new evidence.");
            return;
          }
          family.tree=nextFamily.tree;
          family.evidence=nextFamily.evidence;
          if(family.tree) $("view").value="original";
          renderTrees(); renderReasons();
        }
      }
      gateStatus();
    }
  }finally{refreshing=false;}
}
$("batches").onchange=()=>showBatch(queue.publications.find(b=>b.name===$("batches").value));
$("liveSearch").oninput=$("liveFilter").onchange=()=>{page=0;drawLive();};
$("prevPage").onclick=()=>{page--;drawLive();};
$("nextPage").onclick=()=>{page++;drawLive();};
$("backToList").onclick=()=>$("liveProject").scrollIntoView();
$("refreshLive").onclick=()=>refreshLive().catch(notice);
$("publishTrees").onclick=async()=>{
  try{
    const r=await api("publish",{revision:queue.revision,evidence:queue.evidence});
    await refreshLive();
    $("batches").value=r.name;
    showBatch(r);
  }catch(e){notice(e);}
};
$("addTrees").onclick=async()=>{
  try{await api("trees",{path:$("treePath").value}); await refreshLive();}catch(e){notice(e);}
};
$("gateButton").onclick=async()=>{
  try{
    const reason=$("gateReason").value.trim();
    if(!reason) throw Error("Enter a reason for the family decision.");
    const id=group;
    await api("decision",{revision:family.revision,evidence:family.evidence,decision:{
      family:id,scope:"inference",target:"family",value:family.state.inference?.family?.value==="hold"?"baseline":"hold",reason}});
    queue=await api("queue"); drawLive(); await loadFamily(id);
  }catch(e){notice(e);}
};
(async () => {
  queue = await api("queue");
  if(queue.live){
    $("filter").value="all";
    $("reviewDetail").classList.add("live-detail");
    drawLive();
    setInterval(()=>refreshLive().catch(notice),10000);
  }
  $("session").textContent = queue.reviewer + " · " + queue.groups.length + " families";
  if (!queue.groups.some(r => r.flagged)) $("filter").value = "all";
  showQueue();
  const target = queue.groups.find(r => r.id === new URLSearchParams(location.search).get("family")) || (!queue.live && queue.groups[0]);
  if (target) {
    if (queue.live && !reviewable(target)) { await openLiveRow(target, "family"); return; }
    if (!target.flagged) $("filter").value = "all";
    await loadFamily(target.id);
    if (location.hash === "#treePanel") $("treePanel").scrollIntoView({block:"start"});
  }
})().catch(notice);
