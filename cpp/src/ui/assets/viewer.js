// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
// viewer.js - report of a run: key results, picture of the model, graphs and tables (data: ui/report.cpp)
"use strict";
const RD = (() => {
    const DASH = ["", "8 4", "2 3", "10 3 2 3", "5 2", "1 3", "12 4 4 4", "6 2 1 2 1 2"];
    const WORDS = {
        results: ["Key results", "주요 결과"], model: ["Model", "모델"], graphs: ["Graphs", "그래프"],
        more: ["All outputs by analysis", "해석별 전체 출력"], inputs: ["Inputs and parameters", "입력값과 매개변수"],
        params: ["Parameters of the deck", "입력 파일의 매개변수"], points: ["Operating points", "작동점"],
        files: ["Result files", "결과 파일"], notes: ["Notes of the program", "프로그램 알림"], log: ["Log", "실행 기록"],
        table: ["Table", "표"], save: ["Save picture", "그림 저장"], reset: ["Whole range", "전체 범위"],
        reduced: ["points reduced for display", "표시용으로 점을 줄임"], shown: ["every %-th row", "%행마다 표시"],
        zoom: ["Drag across a graph to enlarge a range.", "그래프를 가로로 끌면 구간이 확대됩니다."],
        turn: ["Drag to turn the model.", "끌어서 모델을 돌려 볼 수 있습니다."],
        rotor: ["turns", "회전부"], casing: ["does not turn", "비회전부"], disk: ["disk", "원판"],
            link: ["bearing or link", "베어링·연결부"],
        unstable: ["unstable from", "불안정 시작"], beam: ["beam", "보"], spring: ["spring", "스프링"], body: ["rigid body",
            "강체"], surface: ["propeller disk", "프로펠러 회전면"], gear: ["gear", "기어"],
        positive: ["vortex, positive", "와류, 양의 세기"], negative: ["vortex, negative", "와류, 음의 세기"],
        view3d: ["3-D", "입체"], top: ["From above", "위"], side: ["From the side", "옆"],
            front: ["Along the first axis", "앞"],
        radius: ["radii enlarged % times", "반경을 %배로 확대"], other: ["한국어", "English"],
            time: ["computed in % s", "계산 시간 %초"],
        name: ["Name", "이름"], value: ["Value", "값"], unit: ["Unit", "단위"], meaning: ["Meaning", "의미"],
            none: ["no value", "값 없음"],
        compare: ["Comparison with published values", "문헌 값과 비교"], quantity: ["Quantity", "항목"],
        computed: ["Computed", "계산"], published: ["Published", "문헌"], difference: ["Difference", "차이"],
            source: ["Source", "출처"],
    };
    let lang = "en";
    try {
        const m = /lang=(\w+)/.exec(location.hash);
        lang = m ? m[1] : localStorage.getItem("rd_lang") || (/^ko/.test(navigator.language) ? "ko" : "en");
    } catch (e) { /* no storage */ }

    const w = (k, x) => (WORDS[k][lang === "ko" ? 1 : 0]).replace("%", x === undefined ? "%" : x);
    const tr = t => !t ? "" : t[lang] !== undefined ? t[lang] : t.en !== undefined ? t.en : "";
    function el(tag, cls, text) {
        const e = document.createElement(tag);
        if (cls) e.className = cls;
        if (text !== undefined) e.textContent = text;
        return e;
    }
    function sv(tag, attributes, parent, text) {
        const e = document.createElementNS("http://www.w3.org/2000/svg", tag);
        for (const k in attributes) e.setAttribute(k, attributes[k]);
        if (text !== undefined) e.textContent = text;
        if (parent) parent.appendChild(e);
        return e;
    }
    function button(text, action, cls) {
        const b = el("button", cls || "", text);
        b.type = "button";
        b.addEventListener("click", action);
        return b;
    }
    const ok = v => v !== null && Number.isFinite(v);
    function num(v, digits) {
        if (!ok(v)) return "";
        if (v === 0) return "0";
        const a = Math.abs(v), d = digits || 5;
        if (a >= 1e7 || a < 1e-3) return v.toExponential(Math.max(d - 2, 1)).replace(/\.?0+e/, "e").replace("e+", "e");
        return v.toLocaleString("en-US", { maximumSignificantDigits: Math.max(d, Math.floor(Math.log10(a)) + 1) });
    }

    // unit as decks write it: um, kg m2, kg m^2
    const unit = u => (u || "").replace(/\bu(?=(m|s|rad)\b)/g, "µ").replace(/\b(k?g|[cmk]?m|s|ft|in)\^?([23])\b/g,
        (all, name, power) => name + (power === "2" ? "²" : "³"));

    // -------------------------------------------------------------------------------------------- axes
    function ticks(a, b, n) {
        const raw = (b - a) / Math.max(n, 1), p = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / p;
        const step = p * (f < 1.4 ? 1 : f < 2.2 ? 2 : f < 3.5 ? 2.5 : f < 7 ? 5 : 10), out = [];
        for (let k = Math.ceil(a / step - 1e-9); k * step <= b + 1e-9 * step; ++k) out.push(k * step || 0);
        return out;
    }
    function logTicks(a, b) {
        const out = [], few = b / a < 300;
        for (let e = Math.floor(Math.log10(a)); e <= Math.ceil(Math.log10(b)); ++e)
            for (const m of few ? [1, 2, 5] : [1]) {
                const v = m * Math.pow(10, e);
                if (v >= a * 0.999 && v <= b * 1.001) out.push(v);
            }
        return out;
    }
    function tickText(v, all) {
        const step = all.length > 1 ? Math.abs(all[1] - all[0]) : 1;
        const big = Math.max(...all.map(Math.abs));
        if (big >= 1e6 || (big < 1e-3 && big > 0)) return v === 0 ? "0"
            : Number(v.toPrecision(4)).toExponential().replace("e+", "e");
        let d = 0;
        for (let q = step; d < 8 && Math.abs(q - Math.round(q)) > 1e-6 * q; q *= 10) ++d;
        return v.toLocaleString("en-US", { minimumFractionDigits: d, maximumFractionDigits: d });
    }

    // ------------------------------------------------------------------------------------------- graph
    // g: x, curves [{label, y, group, line, points, of}], groups, marks, xlabel, ylabel, xlog, ylog, xrange, yrange,
    // join
    function chart(g) {
        const card = el("section", "card" + (g.groups || g.wide ? " wide" : "")), head = el("div", "cardhead");
        const legend = el("div", "legend"), plot = el("div", "plot"), foot = el("div", "muted small");
        const state = { off: new Set(), range: null, table: false, all: false };
        const name = tr(g.title) || g.id;
        head.append(el("h3", "", name));
        const tools = el("div");
        const reset = button(w("reset"), () => { state.range = null; state.all = true; draw(); }, "quiet");
        const tableButton = button(w("table"), () => { state.table = !state.table; draw(); }, "quiet");
        tools.append(reset, tableButton, button(w("save"), save, "quiet"));
        head.append(tools);
        card.append(head, legend, plot, foot);
        foot.textContent = g.file + (g.reduced ? " · " + w("reduced") : "");

        // number of the color: points of a curve have its color
        const color = (c, i) => g.groups ? c.group : c.of !== undefined ? c.of : i;
        // one entry of the legend for each curve, or for each group of curves
        const entries = [];
        if (g.groups) {
            g.groups.forEach((t, i) => {
                if (g.curves.some(c => c.group === i)) entries.push({ key: "g" + i, text: tr(t), style: i });
            });
        } else {
            g.curves.forEach((c, i) => entries.push({ key: "c" + i, text: tr(c.label), style: color(c, i),
                points: c.points }));
            entries.sort((a, b) => a.style - b.style);  // the points of a curve after the curve
        }
        // sample of a curve in a legend: a piece of its line, or a point
        const sample = (e, parent, x0, x1, y) => {
            const paint = `var(--s${e.style % 8 + 1})`;
            if (e.points) sv("circle", { cx: (x0 + x1) / 2, cy: y, r: 4.5, fill: paint }, parent);
            else sv("line", { x1: x0, x2: x1, y1: y, y2: y, stroke: paint, "stroke-width": 2.5,
                "stroke-dasharray": DASH[e.style % 8] }, parent);
        };
        const keyOf = (c, i) => g.groups ? (c.line ? "" : "g" + c.group) : "c" + i;
        const styleOf = (c, i) => {
            if (c.line) return { color: "var(--ink2)", dash: "3 4", width: 1.5 };
            const k = color(c, i);
            return { color: `var(--s${k % 8 + 1})`, dash: DASH[k % 8], width: 2 };
        };
        if (entries.length > 1)
            for (const e of entries) {
                const b = button("", () => {
                    if (state.off.has(e.key)) state.off.delete(e.key); else state.off.add(e.key);
                    b.classList.toggle("off", state.off.has(e.key));
                    b.setAttribute("aria-pressed", String(!state.off.has(e.key)));
                    draw();
                });
                b.setAttribute("aria-pressed", "true");
                sample(e, sv("svg", { width: 26, height: 10 }, b), 1, 25, 5);
                b.append(e.text);
                legend.append(b);
            }
        const visible = () => g.curves.map((c, i) => [c, i]).filter(([c, i]) => !state.off.has(keyOf(c, i)));

        let frame = null, picture = null;
        function draw() {
            plot.textContent = "";
            reset.hidden = state.table || !(state.range || ((g.xrange || g.yrange) && !state.all));
            tableButton.setAttribute("aria-pressed", String(state.table));
            if (state.table) { plot.append(valueTable()); return; }
            picture = render(plot.clientWidth || 560, g.groups ? 440 : 300);
            plot.append(picture);
            interact(picture);
        }
        function valueTable() {
            const box = el("div", "scroll"), t = el("table"), h = el("tr"), n = g.x.length, step = Math.ceil(n / 400);
            const curves = g.curves.filter(c => !c.line).slice(0, 24);
            h.append(el("th", "", tr(g.xlabel)));
            curves.forEach((c, i) => h.append(el("th", "", tr(c.label) || (tr(g.groups[c.group]) + " " + (i + 1)))));
            t.append(h);
            const kept = i => i % step === 0 || curves.some(c => c.points && ok(c.y[i]));
            for (let i = 0; i < n; ++i) {
                if (!kept(i)) continue;
                const r = el("tr");
                r.append(el("td", "", num(g.x[i])));
                for (const c of curves) r.append(el("td", "", num(c.y[i])));
                t.append(r);
            }
            box.append(t);
            if (step > 1) box.append(el("p", "muted small", w("shown", step)));
            return box;
        }
        // draws the graph; width and height in pixels, so that the texts keep their size
        function render(W, H) {
            const svg = sv("svg", { viewBox: `0 0 ${W} ${H}`, height: H, role: "img",
                "aria-label": name, tabindex: 0 });
            let x0 = Infinity, x1 = -Infinity;
            for (const v of g.x) if (ok(v) && !(g.xlog && v <= 0)) { x0 = Math.min(x0, v); x1 = Math.max(x1, v); }
            if (x0 > 0 && x0 < 0.06 * x1 && !g.xlog) x0 = 0;
            if (g.xrange && !state.all) [x0, x1] = g.xrange;
            if (state.range) [x0, x1] = state.range;
            if (!(x1 > x0)) { x0 -= Math.abs(x0) * 0.5 || 1; x1 += Math.abs(x1) * 0.5 || 1; }
            let y0 = Infinity, y1 = -Infinity;
            for (const [c] of visible()) {
                if (c.line) continue;
                for (let i = 0; i < g.x.length; ++i) {
                    const v = c.y[i];
                    if (ok(v) && g.x[i] >= x0 && g.x[i] <= x1 && !(g.ylog && v <= 0)) { y0 = Math.min(y0, v);
                        y1 = Math.max(y1, v); }
                }
            }
            if (!(y1 >= y0)) { y0 = g.ylog ? 0.1 : 0; y1 = 1; }
            if (g.yrange && !state.range && !state.all) [y0, y1] = g.yrange;
            else if (g.ylog) { y0 *= 0.8; y1 *= 1.25; }
            else {
                const flat = Math.max(Math.abs(y0), Math.abs(y1)) * 1e-6;
                if (y1 - y0 <= flat) { const d = Math.max(Math.abs(y0) * 0.05, 1e-12); y0 -= d; y1 += d; }
                if (y0 > 0 && y0 < 0.5 * y1) y0 = 0;
                if (y1 < 0 && y1 > 0.5 * y0) y1 = 0;
                const d = 0.05 * (y1 - y0);
                if (y0 !== 0) y0 -= d;
                if (y1 !== 0) y1 += d;
            }
            const yt = g.ylog ? logTicks(y0, y1) : ticks(y0, y1, H / 55), ytext = yt.map(v => g.ylog ? num(v)
                : tickText(v, yt));
            const left = 30 + 6.6 * Math.max(1, ...ytext.map(s => s.length)), top = 12, bottom = 46;
            const xticks = width => g.xlog ? logTicks(x0, x1) : ticks(x0, x1, width / 85);
            const xname = (v, all) => g.xlog ? num(v) : tickText(v, all);
            const guess = xticks(W - left - 18), end = guess.length ? xname(guess[guess.length - 1], guess) : "";
            const right = Math.max(18, 5 + 3.5 * end.length);   // half of the last number stands beside the axis
            const PW = Math.max(W - left - right, 40), PH = H - top - bottom, L = Math.log10;
            const X = g.xlog ? v => left + PW * (L(v) - L(x0)) / (L(x1) - L(x0)) : v => left + PW *
                (v - x0) / (x1 - x0);
            const Y = g.ylog ? v => top + PH * (1 - (L(v) - L(y0)) / (L(y1) - L(y0))) : v => top + PH *
                (1 - (v - y0) / (y1 - y0));
            const back = g.xlog ? p => Math.pow(10, L(x0) + (p - left) / PW * (L(x1) - L(x0))) : p => x0 +
                (p - left) / PW * (x1 - x0);
            const xt = xticks(PW);
            yt.forEach((v, i) => {
                sv("line", { x1: left, x2: left + PW, y1: Y(v), y2: Y(v), stroke: v === 0 ? "var(--axis)"
                    : "var(--grid)" }, svg);
                sv("text", { x: left - 7, y: Y(v) + 4, "text-anchor": "end" }, svg, ytext[i]);
            });
            xt.forEach(v => {
                sv("line", { x1: X(v), x2: X(v), y1: top + PH, y2: top + PH + 4, stroke: "var(--axis)" }, svg);
                sv("text", { x: X(v), y: top + PH + 18, "text-anchor": "middle" }, svg, xname(v, xt));
            });
            sv("line", { x1: left, x2: left + PW, y1: top + PH, y2: top + PH, stroke: "var(--axis)" }, svg);
            sv("text", { x: left + PW / 2, y: H - 8, "text-anchor": "middle" }, svg, tr(g.xlabel));
            sv("text", { x: 0, y: 0, "text-anchor": "middle", transform: `translate(13 ${top + PH / 2}) rotate(-90)` },
                svg, tr(g.ylabel));
            const id = "clip" + Math.random().toString(36).slice(2), defs = sv("defs", {}, svg);
            sv("rect", { x: left, y: top - 4, width: PW, height: PH + 6 }, sv("clipPath", { id }, defs));
            const area = sv("g", { "clip-path": `url(#${id})` }, svg), lines = [], published = [];
            for (const [c, i] of visible()) {
                const s = styleOf(c, i);
                if (c.points) { published.push([c, s]); continue; }
                let d = "", pen = false, points = 0, last = 0;
                for (let k = 0; k < g.x.length; ++k) {
                    const v = c.y[k];
                    if (!ok(v) || !ok(g.x[k]) || (g.ylog && v <= 0) || (g.xlog && g.x[k] <= 0)) {
                        if (!g.join) pen = false; continue; }
                    d += (pen ? "L" : "M") + X(g.x[k]).toFixed(1) + " " + Y(v).toFixed(1);
                    pen = true;
                    ++points;
                    last = k;
                }
                if (points === 1) sv("circle", { cx: X(g.x[last]), cy: Y(c.y[last]), r: 4, fill: s.color }, area);
                sv("path", { d, fill: "none", stroke: s.color, "stroke-width": s.width, "stroke-dasharray": s.dash,
                    "stroke-linejoin": "round" }, area);
                if (c.line && points > 1) {              // name of the line at its last point inside the graph
                    let k = last;
                    while (k > 0 && (g.x[k] > x1 || c.y[k] > y1 || !ok(c.y[k]))) --k;
                    lines.push([X(g.x[k]) - 8, Math.max(Y(c.y[k]) + 15, top + 12), tr(c.label)]);
                }
            }
            for (const [c, s] of published)          // above all curves, whole also at the edges of the graph
                for (let k = 0; k < g.x.length; ++k)
                    if (ok(c.y[k]) && g.x[k] >= x0 && g.x[k] <= x1 && c.y[k] >= y0 && c.y[k] <= y1) sv("circle", {
                        cx: X(g.x[k]), cy: Y(c.y[k]), r: 5, fill: s.color, stroke: "var(--surface)",
                        "stroke-width": 2 }, svg);
            for (const [x, y, text] of lines) sv("text", { x, y, "text-anchor": "end", stroke: "var(--surface)",
                "stroke-width": 3, "paint-order": "stroke" }, area, text);
            const used = [];
            for (const [mx, my, unit, kind] of g.marks || []) {
                if (mx < x0 || mx > x1 || my < y0 || my > y1) continue;
                const unstable = kind === "warning";
                const text = (unstable ? w("unstable") + " " : "") + num(mx, 4) + " " + unit;
                const px = X(mx), py = Y(my), width = 6.4 * text.length + (unstable ? 12 : 0);
                if (unstable) {
                    const d = "M" + px + "," + (py - 7) + "l7,12h-14z";
                    sv("path", { d, fill: "var(--s8)", stroke: "var(--surface)", "stroke-width": 1.5 }, area);
                } else sv("circle", { cx: px, cy: py, r: 4.5, fill: "var(--ink)", stroke: "var(--surface)",
                    "stroke-width": 2 }, area);
                let tx = px - 9, ty = py - 8;      // beside the point, above and to the left of the order line
                if (tx - width < left) tx = left + width + 2;
                if (used.some(u => Math.abs(u[1] - ty) < 13 && tx > u[0] - u[2] && tx - width < u[0])) continue;
                used.push([tx, ty, width]);
                sv("text", { x: tx, y: ty, "text-anchor": "end", class: "name", stroke: "var(--surface)",
                    "stroke-width": 3, "paint-order": "stroke" }, area, text);
            }
            frame = { left, top, PW, PH, X, Y, back, x0, x1, W, H };
            return svg;
        }
        // crosshair with the values of all curves; a drag selects a range of x
        function interact(svg) {
            const over = sv("g", {}, svg), tip = el("div", "tip");
            tip.hidden = true;
            plot.append(tip);
            let start = null, index = -1;
            const pos = e => { const r = svg.getBoundingClientRect(); return [(e.clientX - r.left) * frame.W / r.width,
                (e.clientY - r.top) * frame.H / r.height]; };
            const nearest = (v, use) => {
                let best = -1, d = Infinity;
                for (let i = 0; i < g.x.length; ++i) {
                    if (!ok(g.x[i]) || g.x[i] < frame.x0 || g.x[i] > frame.x1 || !use(i)) continue;
                    const q = Math.abs(g.x[i] - v);
                    if (q < d) { d = q; best = i; }
                }
                return best;
            };
            const near = v => nearest(v, () => true);
            // value at the row, or, in a joined curve, at the nearest row that has one
            const at = (c, i) => {
                if (c.points) {                      // a published point stands for itself only: up to 12 pixels away
                    const k = nearest(g.x[i], q => ok(c.y[q]));
                    return k >= 0 && Math.abs(frame.X(g.x[k]) - frame.X(g.x[i])) <= 12 ? k : i;
                }
                if (ok(c.y[i]) || !g.join) return i;
                for (let k = 1; k < g.x.length; ++k) {
                    if (ok(c.y[i - k])) return i - k;
                    if (ok(c.y[i + k])) return i + k;
                }
                return i;
            };
            const row = (c, style, text, value) => {
                const r = el("div", "row"), s = sv("svg", { width: 20, height: 10 }, r);
                if (c.points) sv("circle", { cx: 10, cy: 5, r: 4.5, fill: style.color }, s);
                else sv("line", { x1: 0, x2: 20, y1: 5, y2: 5, stroke: style.color, "stroke-width": 2.5,
                    "stroke-dasharray": style.dash }, s);
                r.append(el("span", "", text), el("b", "", value));
                return r;
            };
            function show(i, py) {
                over.textContent = "";
                tip.textContent = "";
                if (i < 0) { tip.hidden = true; return; }
                index = i;
                const px = frame.X(g.x[i]);
                sv("line", { x1: px, x2: px, y1: frame.top, y2: frame.top + frame.PH, stroke: "var(--ink2)",
                    "stroke-width": 1 }, over);
                tip.append(el("div", "muted", tr(g.xlabel).replace(/ \[.*/, "") + " " + num(g.x[i]) +
                    ((/\[(.*)\]/.exec(tr(g.xlabel)) || ["", ""])[1] ? " " + /\[(.*)\]/.exec(tr(g.xlabel))[1] : "")));
                let list = visible().filter(([c]) => !c.line);
                if (g.groups) {                      // many curves: the nearest one
                    list = list.filter(([c]) => ok(c.y[i])).sort((a, b) => Math.abs(frame.Y(a[0].y[i]) - py) -
                        Math.abs(frame.Y(b[0].y[i]) - py)).slice(0, 1);
                }
                for (const [c, k] of list) {
                    const q = at(c, i), s = styleOf(c, k);
                    if (!ok(c.y[q])) continue;
                    sv("circle", { cx: frame.X(g.x[q]), cy: frame.Y(c.y[q]), r: 4, fill: s.color,
                        stroke: "var(--surface)", "stroke-width": 1.5 }, over);
                    tip.append(row(c, s, tr(c.label) || tr(g.groups[c.group]), num(c.y[q])));
                }
                tip.hidden = false;
                const f = plot.clientWidth / frame.W, room = plot.clientWidth - tip.offsetWidth - 6;
                let tx = px * f + 14;
                if (tx > room) tx = px * f - tip.offsetWidth - 14;
                tip.style.left = Math.max(2, Math.min(tx, room)) + "px";
                tip.style.top = frame.top + 4 + "px";
            }
            svg.addEventListener("pointermove", e => {
                const [px, py] = pos(e);
                if (start !== null) {
                    over.textContent = "";
                    tip.hidden = true;
                    const a = Math.max(Math.min(start, px), frame.left), b = Math.min(Math.max(start, px),
                        frame.left + frame.PW);
                    sv("rect", { x: a, y: frame.top, width: Math.max(b - a, 0), height: frame.PH, fill: "var(--accent)",
                        opacity: 0.16 }, over);
                    return;
                }
                show(px < frame.left - 4 || px > frame.left + frame.PW + 4 ? -1 : near(frame.back(px)), py);
            });
            svg.addEventListener("pointerdown", e => {
                const [px] = pos(e);
                if (e.button === 0 && e.pointerType !== "touch" && px >= frame.left && px <= frame.left + frame.PW) {
                    start = px;
                    svg.setPointerCapture(e.pointerId);
                    e.preventDefault();
                }
            });
            svg.addEventListener("pointerup", e => {
                if (start === null) return;
                const [px] = pos(e), a = Math.max(Math.min(start, px), frame.left), b = Math.min(Math.max(start, px),
                    frame.left + frame.PW);
                start = null;
                over.textContent = "";
                if (b - a > 6) { state.range = [frame.back(a), frame.back(b)]; draw(); }
            });
            svg.addEventListener("pointerleave", () => { if (start === null) show(-1); });
            svg.addEventListener("dblclick", () => { state.range = null; state.all = false; draw(); });
            svg.addEventListener("blur", () => show(-1));
            svg.addEventListener("keydown", e => {
                const step = { ArrowLeft: -1, ArrowRight: 1, PageDown: 10, PageUp: -10 }[e.key];
                if (!step) return;
                e.preventDefault();
                show(Math.min(Math.max((index < 0 ? near(frame.x0) : index) + step, 0), g.x.length - 1), 0);
            });
        }
        // the graph with its title and legend as a PNG file
        function save() {
            const W = 760, H = g.groups ? 470 : 360, svg = render(W, H), items = entries.length > 1
                ? entries.filter(e => !state.off.has(e.key)) : [];
            const rows = [[]];
            let used = 0;
            for (const e of items) {
                const width = 40 + 7.4 * [...e.text].reduce((n, c) => n + (c.charCodeAt(0) > 0x1100 ? 1.6 : 1), 0);
                if (used + width > W - 24) { rows.push([]); used = 0; }
                rows[rows.length - 1].push([e, used]);
                used += width;
            }
            const extra = 30 + (items.length ? 20 * rows.length : 0);
            const all = sv("svg", { xmlns: "http://www.w3.org/2000/svg", width: W, height: H + extra,
                viewBox: `0 0 ${W} ${H + extra}` });
            sv("rect", { width: W, height: H + extra, fill: "var(--surface)" }, all);
            sv("text", { x: 12, y: 21, class: "name", style: "font-size:15px;font-weight:600" }, all, name);
            rows.forEach((r, k) => r.forEach(([e, x]) => {
                sample(e, all, 12 + x, 40 + x, 38 + 20 * k);
                sv("text", { x: 46 + x, y: 42 + 20 * k, class: "name" }, all, e.text);
            }));
            const inner = sv("g", { transform: `translate(0 ${extra})` }, all);
            while (svg.firstChild) inner.append(svg.firstChild);
            exportPng(all, W, H + extra, name);
            draw();
        }
        card.redraw = draw;
        return card;
    }
    // colors of the page in place of the variables, then PNG with three pixels for each unit
    function exportPng(svg, W, H, name) {
        const css = getComputedStyle(document.documentElement);
        let text = new XMLSerializer().serializeToString(svg).replace(/var\((--[\w-]+)\)/g,
            (m, v) => css.getPropertyValue(v).trim());
        text = text.replace(/(<svg[^>]*>)/,
            "$1<style>text{font:12px \"Segoe UI\",\"Malgun Gothic\",sans-serif;" +
            `fill:${css.getPropertyValue("--ink2").trim()}}` +
            `text.name{fill:${css.getPropertyValue("--ink").trim()}}</style>`);
        const image = new Image();
        image.onload = () => {
            const c = document.createElement("canvas");
            c.width = 3 * W;
            c.height = 3 * H;
            c.getContext("2d").drawImage(image, 0, 0, c.width, c.height);
            c.toBlob(b => {
                const a = document.createElement("a");
                a.href = URL.createObjectURL(b);
                a.download = name.replace(/[^\w가-힣 -]+/g, "").trim().replace(/ +/g, "_") + ".png";
                a.click();
                setTimeout(() => URL.revokeObjectURL(a.href), 1000);
            });
        };
        image.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(text);
    }

    // ------------------------------------------------------------------------------- picture of the model
    function swatches(list) {
        const box = el("div", "legend");
        for (const [color, text] of list) {
            const s = el("span", "small");
            const q = sv("svg", { width: 14, height: 12, style: "vertical-align:-1px;margin-right:5px" }, s);
            sv("rect", { x: 0, y: 1, width: 12, height: 10, fill: color, stroke: "var(--axis)" }, q);
            s.append(text);
            s.style.marginRight = "12px";
            box.append(s);
        }
        return box;
    }
    // side view of shafts, disks and links; the radii are enlarged if the model is slender
    function sideView(p, W) {
        let x0 = Infinity, x1 = -Infinity, R = 0;
        for (const b of p.bodies) for (const [a, e, ro] of b.segments) { x0 = Math.min(x0, a); x1 = Math.max(x1, e);
            R = Math.max(R, ro); }
        for (const [, x, r, t] of p.disks) { x0 = Math.min(x0, x - t / 2); x1 = Math.max(x1, x + t / 2);
            R = Math.max(R, r); }
        let sx = (W - 40) / (x1 - x0), k = 1;
        if (2 * R * sx > 300) sx = 300 / (2 * R);
        for (const f of [1, 1.5, 2, 3, 4]) if (2 * R * sx * f <= 260 && (k = f) && 2 * R * sx * f >= 130) break;
        const sr = sx * k, off = (W - sx * (x1 - x0)) / 2, X = x => off + sx * (x - x0);
        const reach = Math.max(R * sr, ...p.links.map(l => Math.max(l[2], l[3]) * sr)) + 10, mid = reach + 6;
        // names under the picture, in as many rows as they need
        const names = p.disks.map(d => [d[0], d[1], d[2]]).concat(p.links.map(l => [l[0], l[1], Math.max(l[2], l[3])]));
        names.sort((a, b) => a[1] - b[1]);
        const rows = [], place = names.map(n => {
            const width = 6.9 * n[0].length + 10, c = Math.min(Math.max(X(n[1]), width / 2 + 2), W - width / 2 - 2);
            let r = 0;
            while (rows[r] !== undefined && rows[r] > c - width / 2) ++r;
            rows[r] = c + width / 2;
            return [r, c];
        });
        const H = 2 * mid + 14 + 16 * rows.length, svg = sv("svg", { viewBox: `0 0 ${W} ${H}`, height: H, role: "img",
            "aria-label": w("model") });
        const rect = (a, e, r0, r1, fill, stroke) => {
            for (const s of r0 > 0 ? [-1, 1] : [0]) {
                const top = s === 0 ? mid - r1 * sr : s < 0 ? mid - r1 * sr : mid + r0 * sr, h = s === 0 ? 2 * r1 * sr
                    : (r1 - r0) * sr;
                sv("rect", { x: X(a), y: top, width: Math.max(sx * (e - a), 0.8), height: Math.max(h, 1), fill, stroke,
                    "stroke-width": 0.7 }, svg);
            }
        };
        names.forEach((n, i) => sv("line", { x1: X(n[1]), x2: place[i][1], y1: mid + n[2] * sr, y2: 2 * mid + 2 + 16 *
            place[i][0], stroke: "var(--grid)" }, svg));
        for (const b of p.bodies.filter(q => !q.turns)) for (const [a, e, ro, ri] of b.segments) rect(a, e, ri, ro,
            "var(--casing)", "var(--axis)");
        for (const [, x, r, t, turns] of p.disks) rect(x - Math.max(t, 3 / sx) / 2, x + Math.max(t, 3 / sx) / 2, 0, r,
            turns ? "var(--disk)" : "var(--casing)", "var(--axis)");
        for (const b of p.bodies.filter(q => q.turns)) for (const [a, e, ro, ri] of b.segments) rect(a, e, ri, ro,
            "var(--rotor)", "var(--ink2)");
        sv("line", { x1: 4, x2: W - 4, y1: mid, y2: mid, stroke: "var(--ink2)", "stroke-width": 0.8,
            "stroke-dasharray": "12 3 3 3" }, svg);
        for (const [, x, r0, r1, ground] of p.links)
            for (const s of [-1, 1]) {
                const a = mid + s * r0 * sr, b = mid + s * r1 * sr, n = 4, step = (b - a) / (n + 1);
                let d = `M${X(x)} ${a}`;               // spring
                if (Math.abs(b - a) > 12) {
                    for (let i = 1; i <= n; ++i) d += `L${X(x) + (i % 2 ? 4 : -4)} ${a + step * i}`;
                }
                sv("path", { d: d + `L${X(x)} ${b}`, fill: "none", stroke: "var(--link)", "stroke-width": 1.8 }, svg);
                if (ground) sv("line", { x1: X(x) - 7, x2: X(x) + 7, y1: b, y2: b, stroke: "var(--link)",
                    "stroke-width": 2.5 }, svg);
            }
        names.forEach((n, i) => sv("text", { x: place[i][1], y: 2 * mid + 13 + 16 * place[i][0],
            "text-anchor": "middle", class: "name" }, svg, n[0]));
        return [svg, k];
    }
    const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    // two horizontal axes and the direction that is upward on the screen
    function frame(up) {
        const e3 = up || [0, 0, 1], a1 = Math.abs(e3[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0], n = dot(a1, e3);
        let e1 = a1.map((v, i) => v - n * e3[i]);
        e1 = e1.map(v => v / Math.hypot(...e1));
        return [e1, [e3[1] * e1[2] - e3[2] * e1[1], e3[2] * e1[0] - e3[0] * e1[2], e3[0] * e1[1] - e3[1] * e1[0]], e3];
    }
    // lines of a multibody model, and of its vortex wakes, in a parallel projection that a drag turns
    function spaceView(p, W, H, view, wakes) {
        const svg = sv("svg", { viewBox: `0 0 ${W} ${H}`, height: H, role: "img", "aria-label": w("model"),
            style: "cursor:grab;touch-action:none" });
        const [e1, e2, e3] = frame(p.up);
        const cy = Math.cos(view.yaw), sy = Math.sin(view.yaw), cp = Math.cos(view.pitch), sp = Math.sin(view.pitch);
        const at = q => { const x = dot(q, e1), y = dot(q, e2), z = dot(q, e3), v = x * sy + y * cy;
            return [x * cy - y * sy, -v * sp - z * cp]; };
        let lo = [Infinity, Infinity], hi = [-Infinity, -Infinity];
        const reach = q => { const a = at(q); for (let i = 0; i < 2; ++i) { lo[i] = Math.min(lo[i], a[i]);
            hi[i] = Math.max(hi[i], a[i]); } };
        for (const l of p.lines) l.points.forEach(reach);
        for (const l of wakes || []) for (let i = 0; i < l.length; i += 4) reach([l[i], l[i + 1], l[i + 2]]);
        const R = Math.max(0, ...p.lines.map(l => l.radius || 0));
        const s = Math.min((W - 110) / Math.max(hi[0] - lo[0], 1e-9), (H - 44) / Math.max(hi[1] - lo[1] + 2 * R, 1e-9));
        const S = q => { const a = at(q); return [W / 2 + s * (a[0] - (lo[0] + hi[0]) / 2),
            H / 2 + s * (a[1] - (lo[1] + hi[1]) / 2)]; };
        const path = q => "M" + q.map(a => a[0].toFixed(1) + " " + a[1].toFixed(1)).join("L");
        // vortices: one path for each sign and each of four strengths
        const strength = {};
        for (const l of wakes || [])
            for (let i = 0, key = null, last = null; i < l.length; i += 4) {
                const q = S([l[i], l[i + 1], l[i + 2]]), c = q[0].toFixed(1) + " " + q[1].toFixed(1);
                if (last) strength[key] = (strength[key] || "") + (last === key ? "" : "M" + last) + "L" + c;
                const g = l[i + 3];
                key = (g < 0 ? "-" : "+") + Math.min(3, Math.floor(4 * Math.sqrt(Math.abs(g))));
                last = c;
            }
        for (const key of Object.keys(strength).sort((a, b) => a[1] - b[1]))
            sv("path", { d: strength[key], fill: "none", stroke: key[0] === "-" ? "var(--s1)" : "var(--s8)",
                "stroke-width": 0.9, opacity: 0.22 + 0.26 * key[1] }, svg);
        const style = [["var(--s1)", 3, ""], ["var(--link)", 1.6, "4 3"], ["var(--s2)", 0, ""], ["var(--ink2)", 1,
            "5 4"], ["var(--s3)", 1.6, ""], ["var(--s2)", 1.6, ""]];
        // beams with a round section in their size: the largest first
        for (const l of p.lines.filter(q => q.radius).sort((a, b) => b.radius - a.radius))
            sv("path", { d: path(l.points.map(S)), fill: "none", stroke: l.inner > 0.6 * l.radius ? "var(--ink2)"
                : style[0][0], "stroke-width": Math.max(2 * l.radius * s, 1), opacity: l.inner > 0.6 * l.radius
                ? 0.2 : 0.45 }, svg);
        const labels = [], used = [];
        const named = p.lines.filter(l => l.name).length <= 14 ? [2, 0, 3]
            : p.lines.filter(l => l.kind === 2).length <= 14 ? [2] : [];
        for (const k of [3, 4, 0, 5, 1, 2])
            for (const l of p.lines.filter(q => q.kind === k)) {
                const q = l.points.map(S);
                if (k === 4) sv("path", { d: path(q), fill: style[k][0], "fill-opacity": 0.12, stroke: "none" }, svg);
                if (k === 2) {
                    if (q.length > 1)
                        sv("path", { d: path(q), fill: "none", stroke: style[k][0], "stroke-width": 1.6 }, svg);
                    sv("circle", { cx: q[0][0], cy: q[0][1], r: 5, fill: style[k][0], stroke: "var(--surface)",
                        "stroke-width": 1.5 }, svg);
                } else sv("path", { d: path(q), fill: "none", stroke: wakes && k === 0 ? "var(--ink)" : style[k][0],
                    "stroke-width": l.radius ? 1.2 : style[k][1], "stroke-dasharray": style[k][2] }, svg);
                if (k === 0 && !wakes) for (const a of q) sv("circle", { cx: a[0], cy: a[1], r: 1.6,
                    fill: "var(--surface)", stroke: style[0][0] }, svg);
                if (named.includes(k) && !wakes) labels.push([l.name, q[k === 3 ? 6 : k === 2 ? 0
                    : Math.floor(q.length / 2)], named.indexOf(k)]);
            }
        // a name stands at the first of four places beside its part that is free, or is left out
        for (const [text, a] of labels.sort((x, y) => x[2] - y[2])) {
            const width = 7.6 * text.length;
            for (const [dx, dy] of [[9, -8], [9, 17], [-9 - width, -8], [-9 - width, 17]]) {
                const x = a[0] + dx, y = a[1] + dy;
                if (x < 2 || x + width > W - 2 || used.some(u => x < u[0] + u[2] && x + width > u[0] &&
                    Math.abs(y - u[1]) < 14)) continue;
                used.push([x, y, width]);
                sv("text", { x, y, class: "name", stroke: "var(--surface)", "stroke-width": 3,
                    "paint-order": "stroke" }, svg, text);
                break;
            }
        }
        return svg;
    }
    const VIEWS = [["view3d", -0.65, 0.45], ["top", 0, 1.5708], ["side", 0, 0], ["front", 1.5708, 0]];
    // card with a picture of the model (p), or of the model with the wakes at the end of an analysis (wake)
    function picture(p, wake) {
        const card = el("section", "card"), box = el("div", "plot"), foot = el("div", "muted small"),
            head = el("div", "cardhead");
        const swatch = p.bodies ? [["var(--rotor)", w("rotor")], ["var(--casing)", w("casing")], ["var(--disk)",
            w("disk")], ["var(--link)", w("link")]]
            : wake ? [["var(--ink)", w("beam")], ["var(--s8)", w("positive")], ["var(--s1)", w("negative")]]
                : [["var(--s1)", w("beam")], ["var(--link)", w("spring")], ["var(--s2)", w("body")], ["var(--ink2)",
                    w("surface")], ["var(--s3)", w("gear")]].filter((x, i) => p.lines.some(l => l.kind === i));
        head.append(wake ? el("h3", "", tr(wake.title)) : swatches(swatch));
        card.append(head);
        if (wake) card.append(swatches(swatch));
        // the parts of a shaft lie on one line, which is drawn from the side in a lower picture
        const ends = p.lines ? [0, 1, 2].map(i => { const v = p.lines.flatMap(l => l.points.map(q => q[i]));
            return Math.max(...v) - Math.min(...v); }) : [];
        const straight = p.lines && !wake && ends.filter(d => d > 1e-3 * Math.max(...ends)).length === 1;
        const view = { yaw: VIEWS[0][1], pitch: straight ? 0 : VIEWS[0][2] };
        if (straight) {
            const [e1, e2] = frame(p.up), k = ends.indexOf(Math.max(...ends));
            view.yaw = Math.atan2(-e2[k], e1[k]);
        }
        const draw = () => {
            box.textContent = "";
            const W = box.clientWidth || 1000;
            if (p.bodies) {
                const [svg, k] = sideView(p, W);
                box.append(svg);
                foot.textContent = k === 1 ? "" : w("radius", k);
            } else box.append(spaceView(p, W, straight ? 210 : wake ? 420 : 340, view, wake && wake.lines));
        };
        if (p.lines) {
            const tools = el("div");
            for (const [name, yaw, pitch] of VIEWS) tools.append(button(w(name), () => { view.yaw = yaw;
                view.pitch = pitch; draw(); }, "quiet"));
            head.append(tools);
            foot.textContent = (wake ? wake.file + " · " : "") + w("turn");
            let last = null;
            box.addEventListener("pointerdown", e => { last = [e.clientX, e.clientY];
                box.setPointerCapture(e.pointerId); });
            box.addEventListener("pointermove", e => {
                if (!last) return;
                view.yaw -= (e.clientX - last[0]) * 0.01;
                view.pitch = Math.min(Math.max(view.pitch + (e.clientY - last[1]) * 0.01, -1.5708), 1.5708);
                last = [e.clientX, e.clientY];
                draw();
            });
            box.addEventListener("pointerup", () => { last = null; });
        }
        card.append(box, foot);
        card.redraw = draw;
        return card;
    }

    // -------------------------------------------------------------------------------------------- tables
    // -------------------------------------------------------------------------------------------- tables
    function rowsTable(columns, rows) {
        const box = el("div", "scroll"), t = el("table"), h = el("tr");
        const words = columns.map((c, j) => rows.some(r => r[j] !== "" &&
            !Number.isFinite(Number(String(r[j]).replace(/,/g, "")))));
        columns.forEach((c, j) => h.append(el("th", words[j] ? "text" : "", c)));
        t.append(h);
        for (const r of rows) {
            const q = el("tr");
            r.forEach((c, j) => q.append(el("td", words[j] ? "text" : "", words[j] || c === "" ? c
                : num(Number(String(c).replace(/,/g, "")), 7))));
            t.append(q);
        }
        box.append(t);
        return box;
    }
    // results that stand beside a published or measured value
    function comparison(rows) {
        const card = el("section", "card"), box = el("div", "scroll"), t = el("table"), h = el("tr");
        card.style.margin = "18px 0 4px";
        const sources = rows.some(r => tr(r.source));
        const names = [["quantity", "text"], ["computed", ""], ["published", ""], ["difference", ""]];
        for (const [k, cls] of names.concat(sources ? [["source", "text"]] : [])) h.append(el("th", cls, w(k)));
        t.append(h);
        for (const r of rows) {
            const q = el("tr"), after = r.unit ? " " + unit(r.unit) : "", d = r.value - r.reference;
            const relative = r.reference !== 0 && r.unit !== "%";
            const v = relative ? 100 * d / Math.abs(r.reference) : d;
            const a = Math.abs(v), size = relative ? a.toFixed(a < 1 ? 2 : a < 10 ? 1 : 0) : num(a, 2);
            const text = (Number(size) === 0 ? "" : v > 0 ? "+" : "−") + size + (relative ? " %" : after);
            q.append(el("td", "text", tr(r.label) || r.name), el("td", "", ok(r.value) ? num(r.value, 4) + after
                : w("none")), el("td", "", num(r.reference, 4) + after), el("td", "", ok(r.value) ? text : ""));
            if (sources) q.append(el("td", "text", tr(r.source)));
            t.append(q);
        }
        box.append(t);
        card.append(el("h3", "", w("compare")), box);
        return card;
    }
    function sheet(s) {
        const card = el("section", "card");
        card.append(el("h3", "", tr(s.title)), rowsTable(s.columns.map(tr), s.rows), el("div", "muted small", s.file));
        return card;
    }

    // -------------------------------------------------------------------------------------------- report
    // d: data of the report. o.embedded: part of the page of the program, without title and model picture; o.base:
    // address of the result files. Returns a function that builds the report again, after a change of the language
    function showReport(root, d, o = {}) {
        const charts = [];
        const add = (parent, card) => { parent.append(card); if (card.redraw) charts.push(card); return card; };
        function build() {
            root.textContent = "";
            charts.length = 0;
            document.documentElement.lang = lang;
            const facts = el("p", "muted small", [d.deck, d.program, d.summary, d.model_only ? "" : w("time",
                num(d.seconds, 3))].filter(Boolean).join(" · "));
            if (o.embedded) {
                root.append(facts);
            } else {
                const title = tr(d.title) || d.deck, head = el("header", "head"), text = el("div");
                document.title = title;
                text.append(el("h1", "", title));
                if (tr(d.description)) text.append(el("p", "", tr(d.description)));
                text.append(facts);
                head.append(text, button(w("other"), () => { setLanguage(lang === "ko" ? "en" : "ko"); build(); }));
                root.append(head);
            }
            const compared = d.results.filter(r => ok(r.reference)), plain = d.results.filter(r => !ok(r.reference));
            if (plain.length) {
                const tiles = el("div", "tiles");
                for (const r of plain) {
                    const t = el("div", "tile"), n = el("div", "number", ok(r.value) ? num(r.value, 4) : w("none"));
                    if (r.unit && ok(r.value)) n.append(el("span", "unit", unit(r.unit)));
                    t.append(el("div", "label", tr(r.label) || r.name), n);
                    tiles.append(t);
                }
                root.append(tiles);
            }
            if (compared.length) root.append(comparison(compared));
            if (d.picture && !o.embedded) { root.append(el("h2", "", w("model"))); add(root, picture(d.picture)); }
            if (d.graphs.length) {
                if (!o.embedded) root.append(el("h2", "", w("graphs")));
                root.append(el("p", "muted small", w("zoom")));
                const grid = el("div", "grid");
                if (d.graphs.length === 1) d.graphs[0].wide = true;
                for (const g of d.graphs) add(grid, chart(g));
                root.append(grid);
            }
            for (const k of d.wakes) add(root, picture(d.picture || { lines: [] }, k));
            for (const s of d.tables) root.append(sheet(s));
            if (d.sections.length) {
                const box = el("details"), many = d.sections.length > 1;
                box.append(el("summary", "", w("more")));
                for (const s of d.sections) {
                    const part = el("details");
                    part.append(el("summary", "", s.name + "  (" + s.type + ")"));
                    const grid = el("div", "grid");
                    part.append(grid);
                    let filled = false;
                    const fill = () => {              // drawn when it is opened: a hidden graph has no width
                        if (!part.open || !box.open || filled) return;
                        filled = true;
                        for (const g of s.graphs) add(grid, chart(g)).redraw();
                        for (const t of s.tables) part.append(sheet(t));
                    };
                    part.addEventListener("toggle", fill);
                    box.addEventListener("toggle", fill);
                    if (!many) part.open = true;
                    box.append(part);
                }
                root.append(box);
            }
            const more = (name, node, open) => { const q = el("details"); q.append(el("summary", "", name), node);
                q.open = !!open; root.append(q); };
            if (d.inputs.length || d.params.length) {
                const box = el("div");
                if (d.inputs.length) box.append(rowsTable([w("name"), w("value"), w("unit"), w("meaning")],
                    d.inputs.map(i => [i.name, num(i.value, 7), unit(i.unit), tr(i.label)])));
                if (d.params.length) box.append(el("h3", "", w("params")), rowsTable([w("name"), w("value")],
                    d.params.map(p => [p[0], num(p[1], 9)])));
                if (d.points.length) box.append(el("h3", "", w("points")), rowsTable([w("name"), w("value")],
                    d.points.map(p => [p[0], num(p[1], 9)])));
                box.querySelectorAll("h3").forEach(h => { h.style.margin = "14px 0 4px"; });
                more(w("inputs"), box, d.model_only);
            }
            if (d.notes.length) {
                const list = el("ul", "small");
                for (const n of d.notes) list.append(el("li", "", n));
                more(w("notes") + " (" + d.notes.length + ")", list, d.notes.length <= 3);
            }
            if (d.files.length) {
                const list = el("ul", "small");
                for (const [name, bytes] of d.files) {
                    const li = el("li"), a = el("a", "", name);
                    a.href = (o.base || "") + encodeURIComponent(name);
                    if (o.base) a.target = "_blank";
                    li.append(a, " " + (bytes < 1e6 ? num(bytes / 1e3, 3) + " kB" : num(bytes / 1e6, 3) + " MB"));
                    list.append(li);
                }
                more(w("files"), list);
            }
            if (d.log) more(w("log"), el("pre", "", d.log));
            charts.forEach(c => c.redraw());
            if (/[#&]open/.test(location.hash)) root.querySelectorAll("details").forEach(q => { q.open = true; });
        }
        build();
        let width = root.clientWidth;
        new ResizeObserver(() => {
            if (Math.abs(root.clientWidth - width) < 2) return;
            width = root.clientWidth;
            charts.forEach(c => c.redraw());
        }).observe(root);
        return build;
    }
    function setLanguage(l) {
        lang = l;
        try { localStorage.setItem("rd_lang", l); } catch (e) { /* no storage */ }
    }
    return { showReport, picture, el, button, num, tr, unit, setLanguage, language: () => lang };
})();
const showReport = RD.showReport;
