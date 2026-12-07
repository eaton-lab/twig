"use strict";

// Keep branch geometry independent of tip labels and reference annotation columns.
function drawReviewTree(container, nodes, config) {
  container.replaceChildren();
  if (!nodes?.length) return;
  const ns = "http://www.w3.org/2000/svg";
  const make = (tag, attributes, text) => {
    const el = document.createElementNS(ns, tag);
    for (const [key, value] of Object.entries(attributes)) el.setAttribute(key, value);
    if (text !== undefined) el.textContent = text;
    return el;
  };
  const svg = make("svg", {
    role: "group",
    "aria-label": config.title
  });
  const line = (x1, y1, x2, y2, cls) => make("line", {
    x1,
    y1,
    x2,
    y2,
    class: cls
  });
  const write = (x, y, value, cls) => make("text", {
    x,
    y,
    class: cls
  }, value);
  function action(el, name, callback) {
    el.setAttribute("role", "button");
    el.setAttribute("tabindex", "0");
    el.setAttribute("aria-label", name);
    el.addEventListener("click", callback);
    el.onkeydown = event => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        callback();
      }
    };
  }
  const pos = [];
  let tipCount = 0,
    maximum = 0;
  const step = 30,
    left = 20,
    top = 58;
  function layout(i, depth) {
    const n = nodes[i];
    maximum = Math.max(maximum, depth);
    const childYs = n.children.map(j => layout(j, depth + (config.lengths ? nodes[j].length : 1)));
    const y = childYs.length ? (childYs[0] + childYs.at(-1)) / 2 : top + step * tipCount++;
    pos[i] = {
      depth,
      y
    };
    return y;
  }
  layout(nodes.at(-1).id, 0);
  const tips = nodes.filter(n => !n.children.length);
  const ctx = document.createElement("canvas").getContext("2d");
  ctx.font = "13px system-ui";
  function measuredWidth(values) {
    return values.reduce((w, v) => Math.max(w, ctx.measureText(v).width), 0) + 22;
  }
  const labelWidth = measuredWidth(tips.map(n => config.label(n.label)));
  const columns = config.columns || [];
  const columnWidths = columns.map(c => measuredWidth([c.title, ...tips.map(n => c.value(n.label))]));
  const labelsWidth = labelWidth + columnWidths.reduce((a, b) => a + b, 0);
  const available = container.clientWidth || 900;
  const branches = Math.max(390, available - labelsWidth - left - 35);
  const labelX = left + branches + 20,
    width = labelX + labelsWidth + 8;
  const height = top + tipCount * step + 35;
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.setAttribute("width", Math.ceil(width * config.zoom));
  svg.setAttribute("height", Math.ceil(height * config.zoom));
  pos.forEach(p => {
    p.x = left + branches * p.depth / (maximum || 1);
  });
  if (columns.length) {
    let x = labelX + labelWidth;
    svg.append(write(labelX, 22, "Transcript", "tree-heading"));
    columns.forEach((c, i) => {
      svg.append(write(x, 22, c.title, "tree-heading"));
      x += columnWidths[i];
    });
  }
  for (const n of nodes) {
    const p = pos[n.id];
    if (n.children.length) {
      svg.append(line(p.x, pos[n.children[0]].y, p.x, pos[n.children.at(-1)].y, "edge"));
      for (const j of n.children) {
        const child = nodes[j],
          c = pos[j];
        const edge = line(p.x, c.y, c.x, c.y, "edge");
        const hit = line(p.x, c.y, c.x, c.y, "hit");
        action(hit, "Inspect edge " + (child.label || j), () => config.edge(child));
        svg.append(edge, hit);
        if (config.support && child.children.length && child.label) {
          const support = write((p.x + c.x) / 2, c.y - 4, child.label, "support");
          support.addEventListener("click", () => config.edge(child));
          svg.append(support);
        }
      }
    } else {
      const tip = make("g", {
        class: "tree-tip " + config.highlight(n.label),
        "data-tip": n.label
      });
      tip.append(line(p.x + 2, p.y, labelX - 4, p.y, "tip-guide"));
      tip.append(write(labelX, p.y + 4, config.label(n.label), "tip-name"));
      let x = labelX + labelWidth;
      columns.forEach((c, i) => {
        tip.append(write(x, p.y + 4, c.value(n.label), "tip-field"));
        x += columnWidths[i];
      });
      if (config.select) action(tip, "Inspect " + config.label(n.label), () => config.select(n.label));
      svg.append(tip);
    }
  }
  if (config.lengths && maximum > 0) {
    const unit = 10 ** Math.floor(Math.log10(maximum / 4));
    const scale = [5, 2, 1].map(n => n * unit).find(n => n <= maximum / 4) || unit;
    const end = left + branches * scale / maximum,
      y = height - 18;
    svg.append(line(left, y, end, y, "edge"), line(left, y - 3, left, y + 3, "edge"), line(end, y - 3, end, y + 3, "edge"), write(end + 7, y + 4, scale.toPrecision(2) + " substitutions/site", "scale"));
  }
  container.append(svg);
}
