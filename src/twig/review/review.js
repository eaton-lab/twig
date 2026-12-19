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
  return (family.copies[pid]?.assembly || "").replace(/^([A-Z])[a-z]+_(?=[a-z])/, "$1. ").replaceAll("_", " ") + " · " + label(pid);
}
const screen = () => family.tree?.screen;
const percent = value => value != null && value !== "" && Number.isFinite(Number(value)) ? (100 * Number(value)).toFixed(1) + "%" : "—";
const readable = text => (text || "").replaceAll("_", " ");
const pairId = () => $("peer").value;
const highlight = p => p === selected ? "active" : p === pairId() ? "peer" : "";
const assembly = p => family.copies[p]?.assembly;
const referenceGene = p => family.placements[p]?.genomic_genes || "—";
const alignmentBlockCodons = 32;
function inventory() {
  return queue.groups.find(r => r.id === group);
}
const reasonNames = {
  locus_conflict: "Conflicting locus evidence",
  disputed_terminal_interval: "Disputed coding end",
  divergent_block: "Divergent alignment block",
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
  below_min_samples: "Below study assembly coverage",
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
const flagPageSize = 8;
let flagPage = 0;
const openFlags = new Set();

function flagHeadline(p, item, explained, rows) {
  if (family.locus_flags?.includes(p)) return "Inspect conflicting locus evidence";
  if (screen()?.flags?.includes(p)) return "Inspect conflicting tree placement";
  if (item.reference_loci?.flags?.[p]) return "Inspect a rare reference locus";
  if (family.terminal_intervals?.[p]?.length) return "Check the coding ends";
  if (family.rescue_screen?.some(r => r.protein_id === p && ["priority_review", "isolated_copy"].includes(r.warning)))
    return "Check the rescued copy";
  if (explained.has(p)) return "Keep both · distinct reference genes";
  const pairs = item.reference_loci?.corset_pairs?.[p] || [];
  if (pairs.some(r => r.status === "shared")) return "Compare exon paths at the shared gene";
  if (pairs.length && pairs.every(r => r.status === "distinct")) return "Check support for distinct reference genes";
  if (rows.some(r => r.trigger.split(";").includes("trinity_corset_disagreement"))) return "Resolve the Trinity–Corset disagreement";
  if (rows.some(r => r.peer_id)) return "Compare overlapping reference hits";
  return rows[0]?.evidence_note || readable(rows[0]?.trigger) || "Inspect copy evidence";
}

function renderReasons() {
  const item = inventory(), aligned = Object.keys(family.seqs);
  const included = aligned.filter(p => family.state.full?.[p]?.value !== "exclude");
  $("routing").textContent = item.decision === "hold" ? "Held from tree inference" : item.flagged_ids.length ? "Transcript review cases" : item.flagged ? "Family flagged for review" : "Automatic baseline";
  $("guidance").textContent = item.decision === "hold" ? readable(item.reason) : included.length + " of " + aligned.length + " aligned copies in the next full-family FASTA.";
  const panel = $("flags"), familyFlags = $("familyFlags");
  panel.replaceChildren();
  familyFlags.replaceChildren();
  showNativeTies(familyFlags);
  for (const pair of family.phased_neighborhoods || []) {
    const card = node("details");
    card.className = "flag-copy";
    const title = pair.sample + " · " + pair.haplotypes.join(" / ");
    const score = v => v == null ? "unassessed" : (100 * v).toFixed(1) + "%";
    card.append(node("summary", title + " · " + readable(pair.status)));
    (pair.assemblies || pair.samples).forEach((assembly, i) => card.append(node("p",
      assembly + " · " + pair.loci[i].join(" / ") + " · " + pair.copies[i].map(label).join(", "))));
    card.append(node("p", pair.anchors.length + " reciprocal neighbor matches. Flank word similarity upstream " +
      score(pair.up) + ", downstream " + score(pair.down) + ". Both copies remain available. Shared neighborhoods alone cannot establish allelism."));
    familyFlags.append(card);
  }
  const core = item.shared_core;
  if (core?.status === "warning") {
    const card = node("div");
    card.className = "flag-copy";
    card.append(node("h3", "Weak shared alignment core"),
      node("p", core.reasons.map(readable).join(" · ")),
      node("p", core.covered.length + " of " + core.copies + " copies cover the same guide window. This warning leaves the family eligible under its existing coverage rule."));
    if (core.outside.length) card.append(node("p", "Outside the window: " + core.outside.map(pretty).join(", ")));
    familyFlags.append(card);
  } else if (core?.status === "unassessed") {
    familyFlags.append(node("p", "Shared core unassessed. " + (core.detail || core.reasons.map(readable).join(" · "))));
  }
  // Lower the priority of the naming disagreement only when every peer is
  // explained and no independent reason still needs a decision on this copy.
  const explained = new Set();
  for (const [id, pairs] of Object.entries(item.reference_loci?.corset_pairs || {})) {
    if (pairs.length && pairs.every(r => r.status === "distinct" && r.other_samples && r.peer_other_samples)
        && family.exceptions.filter(r => r.protein_id === id).every(r => r.trigger === "trinity_corset_disagreement")
        && !family.locus_flags?.includes(id) && !family.terminal_intervals?.[id]?.length && !item.reference_loci.flags?.[id]
        && !screen()?.flags?.includes(id) && !item.flags?.includes(id)
        && !family.rescue_screen?.some(r => r.protein_id === id && ["priority_review", "isolated_copy"].includes(r.warning)))
      explained.add(id);
  }
  const cases = groupFlagCases(item, explained);
  const views = ["pending", "low", "explained", "decided"];
  const labels = {pending: "Priority cases", low: "Low priority", explained: "Explained by reference", decided: "Decision recorded", all: "All cases"};
  const counts = Object.fromEntries(views.map(key => [key, cases.filter(c => c.status === key).length]));
  const view = $("flagView");
  for (const option of view.options) {
    const count = option.value === "all" ? cases.length : counts[option.value];
    option.textContent = labels[option.value] + " (" + count + ")";
  }
  $("summary").textContent = [Object.keys(family.copies).length + " input transcripts",
    counts.pending + (counts.pending === 1 ? " priority case" : " priority cases"), item.tree_status].join(" · ");
  const search = $("flagSearch").value.trim().toLowerCase();
  const matches = cases.filter(c => (view.value === "all" || c.status === view.value) &&
    c.members.some(p => pretty(p).toLowerCase().includes(search) || p.toLowerCase().includes(search)));
  matches.sort((a, b) => views.indexOf(a.status) - views.indexOf(b.status));
  flagPage = Math.min(flagPage, Math.max(0, Math.ceil(matches.length / flagPageSize) - 1));
  const start = flagPage * flagPageSize;
  $("flagControls").hidden = !cases.length;
  $("flagPrev").disabled = !start;
  $("flagNext").disabled = start + flagPageSize >= matches.length;
  $("flagRange").textContent = matches.length ? (start + 1) + "–" + Math.min(start + flagPageSize, matches.length) + " of " + matches.length + " cases" : search ? "No matching cases" : "No cases in this view";
  for (const c of matches.slice(start, start + flagPageSize)) panel.append(caseCard(c, item));
  const copyTriggers = new Set(["copy_assessment", "alignment_only_nomination", "overlapping_reference_span", "trinity_corset_disagreement"]);
  const familyIssues = family.exceptions.filter(row => !row.protein_id).flatMap(row => row.trigger.split(";")).filter(k => !copyTriggers.has(k));
  if (familyIssues.length) familyFlags.append(node("p", familyIssues.map(k => reasonNames[k] || readable(k)).join(" · ")));
}

function showNativeTies(panel) {
  // Compare complete filtered rows within each voucher, including unflagged copies.
  const bySample = new Map();
  for (const [p, seq] of Object.entries(family.seqs)) {
    const parent = family.source_parents?.[p];
    if (parent?.kind !== "gff" || !seq) continue;
    const sample = family.copies[p].assembly;
    if (!bySample.has(sample)) bySample.set(sample, new Map());
    const rows = bySample.get(sample);
    if (!rows.has(seq)) rows.set(seq, []);
    rows.get(seq).push(p);
  }
  for (const [sample, rows] of bySample) {
    for (const ids of rows.values()) {
      if (ids.length < 2) continue;
      const loci = new Set(), missing = ids.some(p => !family.source_parents[p].gene);
      for (const p of ids) {
        const {contig, gene} = family.source_parents[p];
        if (contig && gene) loci.add(JSON.stringify([contig, gene]));
      }
      if (loci.size < 2 && !missing) continue;
      const card = node("details");
      const evidence = (family.native_neighborhoods || []).filter(pair => pair.copies.every(p => ids.includes(p)));
      const differentContigs = new Set(ids.map(p => family.source_parents[p].contig)).size > 1;
      const status = evidence.length === 1 ? neighborhoodHeading(evidence[0]) :
        differentContigs ? "separate native contigs" : loci.size > 1 ? "distinct native genomic loci" : "native locus unresolved";
      card.append(node("summary", sample + " · Identical in this tree alignment · " + status));
      for (const p of ids) {
        const {contig, gene} = family.source_parents[p];
        card.append(node("p", label(p) + " · " + (gene ? contig + " / " + gene : "GFF parent unresolved")));
      }
      for (const pair of evidence) showNeighborhood(card, pair);
      if (differentContigs && !evidence.length) card.append(node("small", "Native neighborhood evidence unassessed."));
      panel.append(card);
    }
  }
}

function neighborhoodHeading(pair) {
  const [a, b] = pair.loci;
  return a?.chromosome && b?.chromosome && a.chromosome !== b.chromosome
    ? "Different named chromosomes · " + a.chromosome + " and " + b.chromosome
    : pair.result;
}

function showNeighborhood(card, pair) {
  const section = node("section");
  section.append(node("strong", pair.copies.map(label).join(" / ")), node("p", neighborhoodHeading(pair)));
  for (const locus of pair.loci) {
    section.append(node("small", [locus.gene, locus.chromosome && "chromosome " + locus.chromosome,
      locus.contig + ":" + locus.start + "–" + locus.end + " (" + locus.strand + ")", locus.contig_note].filter(Boolean).join(" · ")), node("br"));
  }
  const pct = n => (100 * n).toFixed(1) + "%";
  for (const [key, title] of [["up", "5′ flank"], ["down", "3′ flank"]]) {
    const flank = pair.flanks[key];
    if (flank) section.append(node("p", title + " · " + flank.bp.toLocaleString() + " bp compared · " +
      pct(flank.coverage) + " aligned in order" + (flank.coverage ? " · " + pct(flank.identity) + " identity" : "")));
  }
  if (Object.keys(pair.flanks).length) {
    section.append(node("strong", "Ordered neighboring genes (" + pair.neighbors.length + ")"));
    for (const n of pair.neighbors) section.append(node("p", (n.offset_a < 0 ? "5′ " : "3′ ") + n.gene_a + " / " + n.gene_b +
      " · " + n.pid.toFixed(1) + "% protein identity · " + pct(n.min_protein_coverage) + " coverage"));
    section.append(node("small", "Shared flanks can occur in alternate haplotypes and recent duplications. Both copies remain available."));
  }
  card.append(section);
}

function groupFlagCases(item, explained) {
  const groups = new Map();
  for (const p of item.flagged_ids) {
    const assembly = family.copies[p]?.assembly;
    const gene = assembly && /^(?:TRINITY_)?(DN[0-9]+_c[0-9]+_g[0-9]+)_i[0-9]+(?:\.p[0-9]+)?$/.exec(label(p))?.[1];
    // An unmatched identifier stays independent, even when its best reference hit
    // or its display label happens to match another copy.
    const parent = family.source_parents?.[p];
    const native = parent?.kind === "gff";
    const key = JSON.stringify(native ? (parent.gene ? [assembly, "gff", parent.contig, parent.gene] : [p])
      : gene ? [assembly, gene] : [p]);
    if (!groups.has(key)) groups.set(key, {key, title: (native ? parent.gene : gene) || label(p), assembly, members: [], statuses: new Set(), reasons: new Set()});
    const c = groups.get(key);
    const rows = family.exceptions.filter(r => r.protein_id === p);
    const ends = family.terminal_intervals?.[p] || [];
    const triggers = rows.flatMap(r => r.trigger.split(";"));
    const hasOtherWarning = family.locus_flags?.includes(p) || triggers.some(t => t && t !== "disputed_terminal_interval") ||
      item.reference_loci?.flags?.[p] || screen()?.flags?.includes(p) || item.flags?.includes(p) ||
      family.rescue_screen?.some(r => r.protein_id === p && ["priority_review", "isolated_copy"].includes(r.warning));
    const decision = family.state.full?.[p]?.value;
    const decided = ["include", "exclude"].includes(decision) || family.state.sample?.[assembly]?.value === "exclude";
    // A keep-supported or absent end can be deferred only if it is the sole warning.
    const low = ends.length && !hasOtherWarning && (!Object.hasOwn(family.seqs, p) || ends.every(t => t.decision === "keep"));
    const status = decided ? "decided" : explained.has(p) ? "explained" : low ? "low" : "pending";
    c.members.push(p);
    c.statuses.add(status);
    if (status === "pending") {
      if (triggers.includes("trinity_corset_disagreement")) c.reasons.add("Compare Corset representatives");
      if (ends.length && ends.some(t => t.decision !== "keep")) c.reasons.add("Inspect coding ends");
      if (!triggers.includes("trinity_corset_disagreement") && (!ends.length || hasOtherWarning)) c.reasons.add(flagHeadline(p, item, explained, rows));
    }
  }
  for (const c of groups.values()) {
    // One unsettled copy keeps its entire case available, including resolved peers.
    c.status = ["pending", "low", "explained", "decided"].find(k => c.statuses.has(k));
    c.members.sort((a, b) => label(a).localeCompare(label(b), undefined, {numeric: true}));
  }
  return [...groups.values()];
}

function alignmentTies(members) {
  const rows = new Map();
  for (const p of members) {
    const seq = family.seqs[p];
    if (!seq) continue;
    if (!rows.has(seq)) rows.set(seq, []);
    rows.get(seq).push(p);
  }
  return [...rows.values()].filter(copies => copies.length > 1);
}

function caseCard(c, item) {
  const card = node("details"), heading = node("summary"), lead = node("span");
  card.className = "flag-entry"; card.dataset.case = c.key;
  lead.className = "flag-lead";
  const voucher = (c.assembly || "").replace(/^([A-Z])[a-z]+_(?=[a-z])/, "$1. ").replaceAll("_", " ");
  const reason = c.status === "pending" ? [...c.reasons].join(" · ") :
    c.status === "explained" ? "Keep both · distinct reference genes" :
    c.status === "decided" ? "Full-family decision recorded" :
    c.members.every(p => !Object.hasOwn(family.seqs, p)) ? "Outside the alignment" : "Coding-end evidence favors keeping the sequence";
  const ties = alignmentTies(c.members);
  lead.append(node("strong", [voucher, c.title].filter(Boolean).join(" · ")), node("small", [ties.length && "Identical in this tree alignment", reason].filter(Boolean).join(" · ")));
  heading.append(lead, node("small", c.members.length + (c.members.length === 1 ? " copy" : " copies")));
  card.append(heading);
  card.open = openFlags.has(c.key);
  card.ontoggle = () => { if (card.isConnected) card.open ? openFlags.add(c.key) : openFlags.delete(c.key); };
  for (const copies of ties) {
    const originals = copies.map(p => family.markers[p]?.["Original CDS"]);
    const distinct = originals.every(r => r?.unambiguous_sha256) &&
      new Set(originals.map(r => r.unambiguous_sha256)).size > 1;
    const ids = copies.map(p => family.source_parents?.[p]?.kind === "gff" ? label(p) : label(p).split("_").at(-1));
    const detail = distinct ? " Full CDSs differ (" + originals.map(r => r.length).join(", ") + " nt respectively)." : "";
    const unresolved = distinct && !copies.some(p => family.state.full?.[p]) &&
      family.state.sample?.[c.assembly]?.value !== "exclude" &&
      !(family.representatives || []).some(r => r.members.every(p => copies.includes(p)));
    card.append(node("p", "Identical in this tree alignment: " + ids.join(", ") + "." + detail +
      (unresolved ? " Representative unresolved." : "")));
  }
  for (const proposal of family.representatives || []) {
    if (!c.members.includes(proposal.members[0])) continue;
    const controls = node("div"), pick = node("select"), caption = node("label", "Tree representative ");
    controls.className = "tools";
    const reference = proposal.kind === "reference_coverage";
    options(pick, proposal.members.map(p => [p, label(p)]));
    caption.append(reference ? node("strong", label(proposal.members[0])) : pick);
    const approve = node("button", reference ? "Approve " + label(proposal.members[0]).split("_").at(-1) + " for this tree" : "Approve representative");
    const detail = node("p");
    function describe() {
      const other = proposal.members.filter(p => p !== pick.value).map(label);
      const basis = reference ? "Reference-supported choice. Full CDSs differ." : "Identical full CDS and filtered rows.";
      detail.textContent = basis + " Keep " + label(pick.value) + "; exclude " +
        other.join(", ") + " from the full-family tree input. " +
        (pick.selectedIndex ? "Reviewer-selected representative." : proposal.reason.replace(/\.$/, "") + ".") +
        (proposal.spans?.[pick.value] ? " Aligned transcript span: " + proposal.spans[pick.value] + " nt." : "");
    }
    describe();
    pick.onchange = describe;
    approve.onclick = async () => {
      const id = group;
      approve.disabled = true;
      try {
        await api("decision", {revision: family.revision, evidence: family.evidence,
          decision: {family: id, scope: "representative", target: pick.value, proposal: proposal.key}});
        queue = await api("queue");
        if (queue.live) drawLive();
        if (group === id) await loadFamily(id);
        notice("Representative decision saved for " + id + ".");
      } catch (err) { notice(err); } finally { approve.disabled = false; }
    };
    controls.append(caption, approve);
    card.append(detail, controls);
  }
  const grid = node("table"), head = grid.createTHead().insertRow(), tbody = grid.createTBody();
  for (const title of ["Transcript / parent", "Reference placement", "Coding ends", "Full-family export"]) head.append(node("th", title));
  for (const p of c.members) renderCaseCopy(tbody.insertRow(), p, item);
  const scroll = node("div");
  scroll.className = "scroll case-table"; scroll.append(grid); card.append(scroll);
  return card;
}

function renderCaseCopy(tr, p, item) {
  tr.dataset.copy = p;
  const rows = family.exceptions.filter(row => row.protein_id === p);
  const saved = family.state.full?.[p], hasRow = Object.hasOwn(family.seqs, p);
  const sampleExcluded = family.state.sample?.[family.copies[p]?.assembly]?.value === "exclude";
  const excluded = saved?.value === "exclude";
  const placement = family.placements?.[p];
  const locus = family.locus_evidence?.records[p];
  const ident = tr.insertCell();
  ident.append(node("strong", label(p)), node("small", placement?.parent || locus?.parent || "Parent unassessed"));
  const reference = tr.insertCell();
  reference.append(node("span", [placement?.chrom, placement?.gene].filter(Boolean).join(" · ") || locus?.copy || "—"),
    node("small", readable(placement?.disposition || locus?.support) || "Unassessed"));
  const terminals = tr.insertCell();
  terminals.textContent = (family.terminal_intervals?.[p] || []).map(t => (t.side === "left" ? "5′ " : "3′ ") + readable(t.decision)).join(" · ") || "—";
  const controls = tr.insertCell();
  const badge = node("span", !hasRow ? "Absent" : excluded || sampleExcluded ? "Excluded" : "Included");
  badge.className = "status " + (!hasRow ? "outside" : badge.textContent.toLowerCase());
  controls.append(badge);
  const reasons = node("ul"), peers = new Set();
  if (locus) {
    for (const flag of locus.flags) reasons.append(node("li", readable(flag)));
    for (const [target, match] of Object.entries(locus.placements))
      reasons.append(node("li", [target, match.gene, readable(match.disposition)].filter(Boolean).join(" · ")));
  }
  const ends = family.terminal_intervals?.[p];
  if (ends?.length) {
    const button = node("button", "Inspect " + ends.map(e => e.side === "left" ? "5′" : "3′").join(" and ") + " coding end");
    button.onclick = () => { choose(p); $("terminalPanel").open = true; $("terminalPanel").scrollIntoView({block: "start"}); };
    const item = node("li");
    item.append(button);
    reasons.append(item);
  }
  for (const row of rows) {
    if (row.peer_id) {
      peers.add(row.peer_id);
      reasons.append(node("li", label(row.peer_id) + " shares " + row.overlap_aa + " aligned amino acids on reference protein " + row.reference_protein + "."));
    }
    if (row.evidence_note || !row.peer_id) reasons.append(node("li", row.evidence_note || readable(row.trigger)));
  }
  const ref = item.reference_loci, rare = ref?.flags?.[p];
  const pairs = ref?.corset_pairs?.[p] || [];
  for (const pair of pairs) {
    peers.add(pair.peer);
    if (pair.status === "distinct") {
      reasons.append(node("li", label(p) + " → " + pair.gene + " (" + pair.other_samples + " other vouchers); " +
        label(pair.peer) + " → " + pair.peer_gene + " (" + pair.peer_other_samples + " other vouchers)."));
    } else if (pair.status === "shared") {
      reasons.append(node("li", "Both map to " + pair.gene + ". Inspect coding overlap and splice junctions with " + label(pair.peer) + "."));
    } else {
      reasons.append(node("li", "The placements for " + label(p) + " and " + label(pair.peer) + " do not establish two unique reference genes."));
    }
  }
  if (!pairs.length && family.exceptions.some(r => r.protein_id === p && r.trigger.split(";").includes("trinity_corset_disagreement"))) {
    reasons.append(node("li", "Paired reference placements unassessed."));
  }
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
  const body = node("div");
  body.className = "case-evidence";
  body.append(reasons);
  if (saved) body.append(node("p", "Saved " + readable(saved.value) + " · " + saved.reviewer + " · " + saved.reason));
  if (sampleExcluded) body.append(node("p", "The sample is excluded for this family."));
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
  body.append(actions);
  const detail = node("details");
  detail.append(node("summary", "Evidence and alignment"), body);
  ident.append(detail);
  if (hasRow && !sampleExcluded) {
    const choices = node("div");
    choices.className = "tools";
    for (const [value, title] of [["include", "Keep…"], ["exclude", "Exclude…"]]) {
      const action = node("button", title);
      action.disabled = saved?.value === value;
      action.onclick = () => {
        $("scope").value = "full";
        choose(p);
        $("value").value = value;
        updateSaveLabel();
        $("decisions").scrollIntoView({block: "start"});
        $("reason").focus({preventScroll: true});
      };
      choices.append(action);
    }
    controls.append(choices);
  }
}

$("flagView").onchange = () => { flagPage = 0; renderReasons(); };
$("flagSearch").oninput = () => { flagPage = 0; renderReasons(); };
$("flagPrev").onclick = () => { if (flagPage > 0) flagPage--; renderReasons(); };
$("flagNext").onclick = () => { flagPage++; renderReasons(); };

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
      highlight: name => name === assembly(selected) ? "active" : name === assembly(pairId()) ? "peer" : "",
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
    family.state.sample?.[family.copies?.[p]?.assembly]?.value === "exclude";
  return excluded ? ["excluded", "Excluded from full-family tree inference"] : ["included", "In full-family alignment"];
}
function memberTag(p) {
  const [cls, text] = membership(p),
    tag = node("span", text);
  tag.className = "status " + cls;
  return tag;
}
function renderPlacements() {
  const locus = family.locus_evidence;
  if (locus && !Object.keys(family.placements).length) {
    const mode = $("placementSort").value;
    const rows = Object.entries(locus.records).flatMap(([p, r]) => {
      const pairs = Object.entries(r.placements);
      return (pairs.length ? pairs : [["Native", {}]]).map(([target, hit]) => ({p, r, target, hit}));
    });
    const key = row => mode === "assembly" ? assembly(row.p) :
      row.target + " " + (row.hit[mode] || "");
    rows.sort((a, b) => mode === "coverage" ?
      Number(b.hit.protein_scov || 0) - Number(a.hit.protein_scov || 0) :
      key(a).localeCompare(key(b), undefined, {numeric: true}));
    const table = node("table"), head = table.createTHead().insertRow(), body = table.createTBody();
    for (const heading of ["Assembly / transcript", "Source parent", "Candidate copy", "Support", "Reference", "Chromosome", "Gene", "Coverage", "Placement", "Review"]) head.append(node("th", heading));
    for (const {p, r, target, hit} of rows) {
      const tr = body.insertRow(), button = node("button", pretty(p));
      tr.dataset.copy = p;
      tr.className = highlight(p);
      button.className = "copy-label " + membership(p)[0];
      button.onclick = () => choose(p);
      tr.insertCell().append(button, memberTag(p));
      for (const text of [[r.contig, r.parent].filter(Boolean).join(" · "), r.copy, readable(r.support),
        target, hit.chrom, hit.gene, percent(hit.protein_scov), readable(hit.disposition),
        [...r.flags.map(readable), ...(r.protect ? ["Protected from collapse"] : [])].join(" · ")])
        tr.insertCell().textContent = text || "—";
    }
    $("placement").replaceChildren(table);
    return;
  }
  const mode = $("placementSort").value,
    records = family.placements;
  const val = p => mode === "assembly" ? assembly(p) : mode === "gene" ? records[p]?.genomic_genes : records[p]?.chrom;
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
  for (const s of ["Assembly / transcript", "Current scope / exclusion reason", "Chromosome", "Genomic gene", "Protein hit", "Ref. protein coverage", "Placement result"]) head.append(node("th", s));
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
    card.append(node("p", reason + (span.proposal ? (span.applied ? " · trimmed bases " : " · proposed trim at bases ") + (span.proposal[0]+1) + "–" + span.proposal[1] : "")));
    if (pid) {
      const c = span.coding, ref = span.reference, sj = span.splice, own = span.genome;
      const details = node("dl");
      const line = (label, value) => details.append(node("dt", label), node("dd", value));
      line("Original CDS (standard genetic code)", c ? "First triplet " + c.first + " · last triplet " + (c.last || "incomplete") + ". In-frame stops in or within 6 nt of the interval: " + (c.stops.map(([i,s]) => s + " at " + (i+1)).join(", ") || "none") + ". ATG within 6 nt of the core boundary: " + (c.boundary_starts.map(i => i+1).join(", ") || "none") + "." : "Unassessed · original CDS unavailable.");
      line("Same-sample genome", own?.status === "verified_genomic_sequence" ? own.model + " · " + own.contig + " (" + own.strand + ") · " + own.segments.map(([a,b]) => (a+1)+"–"+b).join(", ") : "Unassessed" + (own?.reason ? " · " + readable(own.reason) : ""));
      const junction = sj.intron ? sj.contig + " (" + sj.strand + ") " + (sj.intron[0]+1) + "–" + sj.intron[1] + " · " : "";
      line("Terminal exon splice junction", junction + (sj.status === "assessed" ? sj.unique_reads + " uniquely mapped reads across " + sj.libraries.filter(l => l.unique_reads > 0).length + " of " + sj.libraries.length + " libraries." : "Unassessed · " + sj.reason + "."));
      line("External protein reference", ref ? ref.assembly + " · " + ref.covered_nt + " of " + (span.end-span.start) + " interval bases covered." + (ref.supporting.length ? " Supporting hits: " + ref.supporting.join(", ") + "." : "") + (ref.partial?.length ? " Partial or weak hits: " + ref.partial.join(", ") + "." : "") + (ref.ending.length ? " Hits ending at the core or skipping this interval: " + ref.ending.join(", ") + "." : "") : "Unassessed · no reference search recorded.");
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
  const locus = family.locus_evidence;
  if (locus) $("ref").textContent = "Parent family " + locus.parent + " · " + Object.keys(locus.records).length + " input sequences · Candidate copies require orthology assessment.";
  $("placementFocus").hidden = !hasSelection;
  $("sequenceFocus").hidden = !hasSelection;
  if (hasSelection) {
    $("placementTitle").textContent = pretty(p);
    if (v) table($("coords"), [v], ["chrom", "gstart", "gend", "strand", "mapq", "genomic_genes", "protein", "near_loci", "protein_identity", "disposition"]);else $("coords").textContent = "No reference placement record for this transcript.";
    table($("hits"), family.hits[p], undefined, "No archived protein hits for this transcript.");
    const evidence = {
      ...family.markers[p]
    };
    if (locus?.records[p]) {
      const row = locus.records[p];
      const records = Object.entries(row.placements).map(([reference, hit]) => ({reference, ...hit}));
      if (records.length && !v) {
        table($("coords"), records, ["reference", "chrom", "gstart", "gend", "strand", "mapq", "gene", "near_loci", "disposition"]);
        table($("hits"), records, ["reference", "protein", "protein_identity", "protein_qcov", "protein_scov", "other_genes"]);
      }
      evidence["Locus evidence before alignment"] = row;
    }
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
let windowsByCopy = new Map();
function renderFrames() {
  const panel = $("framePanel"), list = $("frameRows"), entries = [];
  panel.open = false;
  list.replaceChildren();
  let screened = 0;
  const audited = Object.entries(family.markers || {}).filter(([, value]) => value["Frame audit"]);
  panel.hidden = !audited.length;
  if (panel.hidden) return;
  for (const [pid, observations] of audited) {
    const audit = observations["Frame audit"];
    if (audit.status !== "not_screened") screened++;
    for (const event of audit.events) {
      const disputed = !event.observed && !event.marked_nearby;
      const label = event.kind === "terminal_padding" ? "Terminal padding" : "Internal partial codon";
      const status = event.observed ? "Observed in raw alignment" : disputed ? "Peer support only" : "Marker nearby";
      const text = label + " · " + status + " · CDS base " + event.original_nt + " · pretrim base " + event.pretrim_nt +
        " · raw codon " + event.raw_codon + " · " + readable(event.projection) +
        (event.peer_samples.length ? " · " + event.peer_samples.length + " peer samples" : "");
      const position = family.seqs[pid] ? event.filtered_codon : null;
      if (position) {
        if (!windowsByCopy.has(pid)) windowsByCopy.set(pid, []);
        windowsByCopy.get(pid).push({start: position, end: position, frame: text});
      }
      entries.push({pid, text, position, disputed});
    }
  }
  panel.querySelector("summary").textContent = "Reading frame evidence · " +
    entries.filter(e => e.disputed).length + " peer-only sites · " + screened + " of " + audited.length + " copies screened";
  list.append(node("p", "Peer-only sites appear first. Positions start at 1. Terminal padding can complete a partial codon. Only uniquely mapped sites are highlighted. These observations do not change inclusion."));
  for (const {pid, text, position} of entries.sort((a,b) => Number(b.disputed) - Number(a.disputed))) {
    const line = node("div"), button = node("button", pretty(pid) + (position ? " · codon " + position : " · inspect"));
    button.onclick = () => {
      choose(pid);
      if (!position) return;
      const row = Array.from($("alignment").querySelectorAll(".aln-row")).find(r => r.dataset.copy === pid);
      const block = row?.querySelectorAll("[data-start]")[Math.floor((position-1)/alignmentBlockCodons)];
      block?.scrollIntoView({block: "center", inline: "start"});
      if (block) $("alignment").scrollLeft += ((position-1) % alignmentBlockCodons) * block.getBoundingClientRect().width / Math.min(alignmentBlockCodons, (family.seqs[pid].length-Number(block.dataset.start))/3) - $("alignment").clientWidth/2;
    };
    line.append(button, node("span", text));
    list.append(line);
  }
}
function renderBlockAdvisory() {
  const host = $("blockAdvisory"), review = family.block_advisory;
  host.replaceChildren();
  if (!review) return;
  host.append(node("h3", "Homology preview · primary alignment retained"));
  if (review.blocks.length) host.append(node("p", "Weak similarity can reflect rapid evolution or unrelated sequence. The current alignment keeps these codons."));
  if (review.insertions?.length) {
    const details = node("details");
    const count = review.insertions.reduce((sum, b) => sum + b.end - b.start + 1, 0);
    details.append(node("summary", count + " candidate insertion codons in the preview"));
    for (const b of review.insertions) {
      details.append(node("p", "After primary codon " + b.after + " · skip-trimAl codons " + b.start + "–" + b.end + " · " + b.copies.map(pretty).join(", ")));
    }
    host.append(details);
  }
  for (const [p, ranges] of Object.entries(review.masks || {})) {
    if (!windowsByCopy.has(p)) windowsByCopy.set(p, []);
    for (const [start,end] of ranges) {
      windowsByCopy.get(p).push({start,end,divergent:true});
      const jump = node("button", "Preview mask · " + pretty(p) + " · " + start + "–" + end);
      jump.onclick = () => {
        const row = [...document.querySelectorAll(".aln-row")].find(r => r.dataset.copy === p);
        row?.querySelectorAll("[data-start]")[Math.floor((start-1)/alignmentBlockCodons)]?.scrollIntoView({block:"center",inline:"start"});
      };
      host.append(jump);
    }
  }
  for (const b of review.blocks) {
    const line = node("div"), jump = node("button", "Show codons " + b.start + "–" + b.end);
    jump.onclick = () => {
      const row = document.querySelector(".aln-row[data-copy]");
      row?.querySelectorAll("[data-start]")[Math.floor((b.start - 1) / alignmentBlockCodons)]?.scrollIntoView({block:"center",inline:"start"});
    };
    line.className = "advisory-window";
    const proposed = b.status === "weak" && review.preview_sha256;
    const bounds = b.original ? " · refined from " + b.original.start + "–" + b.original.end : "";
    line.append(jump, node("span", (proposed ? "Omitted in preview only" : "Retained · " + readable(b.reason || b.status)) +
      " · " + percent(b.identity) + " identity · " + percent(b.background) + " expected" + bounds));
    host.append(line);
    for (const p of Object.keys(family.seqs)) {
      if (!windowsByCopy.has(p)) windowsByCopy.set(p, []);
      windowsByCopy.get(p).push({...b, divergent: true});
    }
  }
  const fit = review.comparison;
  if (fit) {
    host.append(node("p", "Preview tree · " + (fit.rf ? "topology changed" : "same topology") +
      " · " + fit.common + " shared splits · " + fit.lost + " lost · " + fit.gained + " gained. A change alone does not identify the better tree."));
    if (fit.rf) {
      const detail = node("details");
      detail.append(node("summary", "Compare changed splits"));
      for (const [label,sides] of [["Primary",fit.lost_sides],["Preview",fit.gained_sides]]) {
        for (const side of sides) detail.append(node("p", label + " · " + side.map(pretty).join(", ")));
      }
      host.append(detail);
    }
  } else if (review.preview_sha256) {
    host.append(node("small", "Tree sensitivity unassessed. Run twig infer-gtrees --block-sensitivity on the alignment project."));
  }
}
function renderAlignmentAdvisory() {
  const panel = $("alignmentAdvisory"), evidence = family.alignment_advisory;
  windowsByCopy = new Map();
  renderBlockAdvisory();
  renderFrames();
  panel.replaceChildren();
  if (!evidence) return;
  if (evidence.status !== "assessed") {
    panel.append(node("small", "Alignment advisory unassessed. " + evidence.reason));
    return;
  }
  for (const w of evidence.windows) {
    for (const p of w.copies) {
      if (!windowsByCopy.has(p)) windowsByCopy.set(p, []);
      windowsByCopy.get(p).push(w);
    }
  }
  if (!evidence.windows.length && !evidence.splits.length && !evidence.extreme) {
    panel.append(node("small", evidence.evaluable_windows ? "No copy-specific disagreement detected." : "Local disagreement unassessed · insufficient comparable peers or flanking codons."));
    return;
  }
  panel.append(node("h3", "Alignment advisories"), node("p", "These observations leave tree eligibility and copy membership unchanged."));
  if (evidence.extreme) panel.append(node("p", "Extreme divergence · median amino-acid identity across eligible cross-assembly copy pairs is " + percent(evidence.median_identity) + "."));
  if (!evidence.evaluable_windows) panel.append(node("small", "Local disagreement unassessed · insufficient comparable peers or flanking codons."));
  for (const w of evidence.windows) {
    const line = node("div"), jump = node("button", "Show codons " + w.start + "–" + w.end);
    jump.onclick = () => { const row = Array.from(document.querySelectorAll(".aln-row")).find(r => r.dataset.copy === w.copies[0]); row?.querySelectorAll("[data-start]")[Math.floor((w.start-1)/alignmentBlockCodons)]?.scrollIntoView({block:"center",inline:"start"}); };
    line.className = "advisory-window";
    line.append(jump, node("span", w.copies.map(pretty).join(" · ")));
    panel.append(line);
  }
  if (evidence.windows.length) panel.append(node("small", "Outlined codons mark the tested window on each affected copy. Other copies provide the comparison."));
  if (evidence.splits.length) {
    const context = node("details");
    context.append(node("summary", "Deeply separated copy groups · " + evidence.groups.length + " groups"));
    context.append(node("p", "Strong similarity within groups can persist across ancient paralogs. Inspect the homology of columns shared between groups."));
    for (const g of evidence.groups) {
      const detail = node("details");
      detail.append(node("summary", "Group " + g.id + " · " + g.copies.length + " copies across " + g.samples + " samples · " + percent(g.within) + " within-group identity"));
      for (const pid of g.copies) {
        const button = node("button", pretty(pid)); button.onclick = () => choose(pid);
        detail.append(button);
      }
      context.append(detail);
    }
    for (const pair of evidence.splits) context.append(node("p", "Groups " + pair.first + " and " + pair.second + " · " + percent(pair.identity) + " median between-group identity"));
    panel.append(context);
  }
}
function colorWindow(element, seq, startCodon, windows) {
  for (let i = 0; i < seq.length; i += 3) {
    const codon = node("span");
    const position = startCodon + i / 3 + 1;
    codon.className = "codon";
    const frame = windows?.find(w => w.frame && position === w.start);
    if (frame) {
      codon.classList.add("frame-codon");
      codon.title = frame.frame;
    } else if (windows?.some(w => position >= w.start && position <= w.end)) {
      codon.classList.add("disputed-codon");
      const divergent = windows.some(w => w.divergent && position >= w.start && position <= w.end);
      codon.title = "Codon " + position + (divergent ? " · divergent block retained in the primary alignment" : " · local amino-acid disagreement window");
    }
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
        colorWindow(block, seq.slice(start, start + alignmentBlockCodons * 3), start / 3, windowsByCopy.get(block.closest(".aln-row").dataset.copy));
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
  options($("root"), [["", "Unrooted"], ...[...pendingMembers].filter(p => family.copies[p].assembly === queue.outgroup).map(p => [p, pretty(p)])], old);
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
  const sample = family.seqs[selected] && family.copies[selected].assembly;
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
  const sample = family.copies[selected].assembly;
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
  $("prior").textContent = scope === "lineage" ? "Choose at most one transcript per assembly. The alignment labels show your draft lineage membership." : !selected ? "Select an aligned transcript to make a copy decision." : !hasCopy ? exclusion(selected) + ". This transcript has no row in the reviewed alignment." : v ? "Saved by " + v.reviewer + " · " + v.value + " · " + v.reason : scope === "selection" ? "Codon eligibility unassessed." : "Full-family membership follows the reviewed alignment.";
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
  if (id !== group) {
    flagPage = 0;
    $("flagSearch").value = "";
    $("flagView").value = "pending";
    openFlags.clear();
    $("terminalPanel").open = false;
  }
  family = next;
  renderAlignmentAdvisory();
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
  const projections = family.rescue_projections || [];
  const models = family.rescue_models || [];
  $("rescuePanel").hidden = !projections.length && !models.length;
  $("fusionDetails").hidden = !projections.length;
  table($("rescueModels"), models.map(m => {
    const h = m.family_homology, p = m.genomic_placement;
    return {
      target: m.assembly, model: m.kind + " " + m.model,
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
  table($("rescueChecks"), projections.map(r => ({
    assembly: r.assembly, rank: r.rank, replay: r.selected ? "Selected" : "Outside replay budget",
    native_check: {possible_fusion: "Possible fusion", unassessed: "Unassessed", no_warning: "No fusion warning"}[r.status],
    basis: readable(r.reason),
    native_genes: r.loci.map(l => l.gene + " (" + l.unique_bp + " unique bp)").join(", ") || "—",
    scaffold: r.contig + " (" + r.strand + ")",
    projected_exons_1_based: r.exons.map(([a,b]) => (a+1) + "–" + b).join(", ")
  })));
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
  const message = row.status === "deferred" ? row.reason : reviewable(row) ? "Alignment available. Select the row to inspect it."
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
  const rows = all.filter(r => (filter === "all" || filter === r.decision || filter === r.aligned || filter === "tree" && r.tree === "available" || filter === "terminal" && r.issues.includes("disputed_terminal_interval") || filter === "divergent" && r.block_count > 0 || filter === "preview" && r.has_preview || filter === "weak_core" && r.shared_core?.status === "warning") && r.id.toLowerCase().includes(term));
  page = Math.max(0, Math.min(page, Math.ceil(rows.length / 50) - 1));
  const t = node("table"), header = t.createTHead().insertRow(), body = t.createTBody();
  for (const name of ["Family", "Aligned", "Samples", "Sequences", "Flagged", "Unflagged", "NT columns", "Informative sites", "Gene tree"]) {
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
    if (row.block_count) statusCell.append(node("small", " · Divergent blocks (" + row.block_count + ")"));
    if (row.preview_mode && row.preview_mode !== "alignment") statusCell.append(node("small", " · Homology preview (" + row.preview_mode + ")"));
    if (row.shared_core?.status === "warning") {
      const advisory = node("small", " · Weak shared core");
      advisory.title = row.shared_core.reasons.map(readable).join(" · ");
      statusCell.append(advisory);
    } else if (row.shared_core?.status === "unassessed") {
      statusCell.append(node("small", " · Shared core unassessed"));
    }
    if (row.issues.includes("disputed_terminal_interval")) statusCell.append(node("small", " · Disputed coding end"));
    const counted = ["completed", "rejected"].includes(row.status);
    for (const value of [row.samples, row.copies, row.flagged_sequences, row.unflagged_sequences, row.columns, row.informative]) {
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
