// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
// app.js - page of the program: list of the decks, input fields, model picture, runs and results (requests: ui/app.hpp)
"use strict";
(() => {
    const { el, button, tr } = RD;
    const WORDS = {
        examples: ["Examples", "예제"], first: ["First examples", "처음 예제"], own: ["My models", "내 모델"],
            runs: ["Results", "해석 결과"],
        none: ["Save an example as your own model, or open an input file.", "예제를 내 모델로 저장하거나 입력 파일을 여십시오."],
        noruns: ["No runs yet.", "아직 실행한 해석이 없습니다."],
        open: ["Open file", "파일 열기"], folder: ["Open folder", "폴더 열기"], inputs: ["Inputs", "입력값"],
        parameters: ["Parameters", "매개변수"], noinputs: ["The deck has no parameters. Change its text instead.",
            "매개변수가 없는 입력 파일입니다. 본문을 직접 고치십시오."],
        model: ["Model", "모델"], run: ["Run", "해석 실행"], stop: ["Stop", "중지"], restore: ["Restore values", "처음 값으로"],
        edit: ["Edit input file", "입력 파일 편집"], hide: ["Close editor", "편집 닫기"], save: ["Save", "저장"],
            saveas: ["Save as my model", "내 모델로 저장"],
        time: ["approximately % s", "약 %초"], minutes: ["approximately % min", "약 %분"], elapsed: ["% s", "%초"],
            of: ["of approximately % s", "/ 약 %초"],
        checking: ["Reading the model ...", "모델을 읽는 중 ..."], line: ["Line %", "%행"], error: ["The model has an error",
            "모델에 오류가 있습니다"],
        running: ["running", "실행 중"], done: ["finished", "완료"], failed: ["failed", "실패"], stopped: ["stopped", "중지됨"],
        results: ["Results", "결과"], page: ["Report in a new window", "보고서를 새 창에서"], files: ["Result files", "결과 폴더"],
            output: ["Output of the program", "프로그램 출력"],
        name: ["Name of the model", "모델 이름"], cancel: ["Cancel", "취소"],
            replace: ["A model with this name exists. Replace it?", "같은 이름의 모델이 있습니다. 바꾸시겠습니까?"],
        yes: ["Replace", "바꾸기"], gone: ["The program has ended. Start it again.", "프로그램이 끝났습니다. 다시 시작하십시오."],
            other: ["한국어", "English"],
        unsaved: ["changed, not saved", "수정됨, 저장 안 됨"], again: ["Changed inputs since this run", "이 결과 이후 입력값이 바뀌었습니다"],
        earlier: ["Earlier result of", "이전 결과"], thickness: ["", ""],
        words: ["Analysis in words", "말로 하는 해석"], ask: ["New request", "새 요청"],
        nomodel: ["Requests in words need a language model in the folder llm (cpp/doc/ASSISTANT.md).",
            "말로 해석을 요청하려면 llm 폴더에 언어 모델이 있어야 합니다 (cpp/doc/ASSISTANT.md)."],
        intro: ["Describe the parts, their data, and the values that you want to know. A language model on this "
            + "computer writes the input file and explains the results; the program computes them. No internet is "
            + "used.",
            "해석할 대상과 자료, 알고 싶은 값을 적으십시오. 이 컴퓨터의 언어 모델이 입력 파일을 쓰고 결과를 설명하며, 계산은 프로그램이 합니다. "
            + "인터넷은 쓰지 않습니다."],
        such: ["For example", "예를 들면"], send: ["Send", "보내기"], more: ["Ask further, or change a value",
            "이어서 묻거나 값을 바꾸십시오"], write: ["Write the request here", "여기에 요청을 적으십시오"],
        keys: ["Enter sends, Shift+Enter starts a new line", "Enter: 보내기, Shift+Enter: 줄 바꿈"],
        about: ["The request is about", "요청 대상"], change: ["Change in words", "말로 바꾸기"],
        local: ["runs on this computer", "이 컴퓨터에서 실행"], processor: ["processor", "CPU"],
        memory: ["This model needs approximately % GB of memory. Its answers can be very slow on this computer.",
            "이 모델은 메모리가 약 % GB 필요합니다. 이 컴퓨터에서는 답이 매우 느릴 수 있습니다."],
        loading: ["Loading the language model", "언어 모델을 불러오는 중"], reading: ["Reading", "읽는 중"],
        thinking: ["Thinking", "생각하는 중"], writing: ["Writing", "쓰는 중"], write_deck: ["Writing the input file",
            "입력 파일을 쓰는 중"], change_deck: ["Correcting the input file", "입력 파일을 고치는 중"],
        checkdeck: ["Checking the model", "모델을 검사하는 중"], rundeck: ["Running the analysis", "해석을 실행하는 중"],
        looking: ["Reading the results", "결과를 읽는 중"], answering: ["Writing the answer", "답을 쓰는 중"],
        steps: ["% steps", "진행 과정 %단계"], wrote: ["Input file written", "입력 파일 작성"], changed: ["Input file changed",
            "입력 파일 수정"], again2: ["Run with other values", "다른 값으로 실행"], copied: ["Copy of an example", "예제 복사"],
        looked: ["Result file read", "결과 파일 확인"], manual: ["Manual read", "설명서 확인"], example: ["Example read", "예제 확인"],
        mistake: ["Error, being corrected", "오류, 고치는 중"], given: ["Your values", "주신 값"], assumed: ["Assumed values",
            "가정한 값"], fromexample: ["Values of the example", "예제의 값"], setting: ["Settings of the analysis", "해석 설정"],
        computed: ["Computed values", "계산한 값"],
        openrun: ["Open inputs and results", "입력값과 결과 열기"], ran: ["Analysis", "해석"],
        unknown: ["Numbers of the answer that are neither in the request nor in the results (computed by the language "
            + "model, or wrong): %", "요청과 결과 파일에 없는 숫자(언어 모델이 계산했거나 틀린 값일 수 있음): %"],
        conversions: ["Values of the answer that are not equal in their two units: %",
            "답에 두 단위로 적은 값이 서로 맞지 않음: %"],
        restarted: ["The program of the language model ended and was started again", "언어 모델 프로그램이 끝나서 다시 시작함"],
        proposed: ["No analysis was run for this answer. These numbers are proposals of the language model, not "
            + "results: %", "해석을 실행하지 않고 쓴 답입니다. 다음 숫자는 언어 모델의 제안이며 해석 결과가 아닙니다: %"],
        toomany: ["The request was not finished within the largest number of steps. Divide it, or give more data.",
            "정해진 단계 안에 끝내지 못했습니다. 요청을 나누거나 자료를 더 주십시오."],
        nostart: ["The language model did not start. Check that the files in llm/model are complete and that the "
            + "computer has enough memory. The examples and input files work without it. Last messages of its program:",
            "언어 모델을 시작하지 못했습니다. llm/model의 파일이 온전한지, 컴퓨터의 메모리가 충분한지 확인하십시오. 예제와 입력 파일은 "
            + "언어 모델 없이도 쓸 수 있습니다. 언어 모델 프로그램의 마지막 메시지:"],
        ended: ["The work was stopped.", "작업을 중지했습니다."], others: ["% more", "%개 더 보기"],
    };
    // requests that the page proposes
    const SUCH = [["A steel shaft (diameter 40 mm, length 900 mm) turns in two bearings, 50 mm from each end, each "
        + "with a stiffness of 5e7 N/m and a damping of 2000 N s/m. A steel disk (diameter 250 mm, width 30 mm, "
        + "eccentricity 20 µm) is in the middle. What are the critical speeds up to 12,000 rpm and the largest "
        + "amplitude of the disk?",
        "지름 40 mm, 길이 900 mm인 강철 축이 양 끝에서 50 mm 안쪽에 있는 베어링 두 개로 지지된다. 베어링의 강성은 각각 5×10^7 N/m, "
        + "감쇠는 2000 N·s/m이다. 축 가운데에 지름 250 mm, 두께 30 mm인 강철 원판이 있고 편심은 20 µm이다. 12,000 rpm까지의 "
        + "위험속도와 원판의 최대 진폭을 알려줘."],
        ["A motor (inertia 0.05 kg m²) drives a load (2.5 kg m²) through a shaft with a torsional stiffness of 12,000 "
        + "N m/rad, a gear pair with the ratio 2.5:1 (pinion 0.004 kg m², gear wheel 0.09 kg m²), and a second shaft "
        + "with 55,000 N m/rad. What are the torsional natural frequencies?",
        "모터(관성 0.05 kg·m²)가 비틀림 강성 12,000 N·m/rad인 축, 감속비 2.5:1인 기어(피니언 0.004 kg·m², 큰 기어 0.09 kg·m²), "
        + "비틀림 강성 55,000 N·m/rad인 두 번째 축을 거쳐 부하(2.5 kg·m²)를 돌린다. 비틀림 고유진동수를 구해줘."],
        ["A TPE331 turboprop flies at 5,000 m with an equivalent airspeed of 90 m/s and a propeller thrust of 3,000 N. "
        + "What are the pitch, the propeller efficiency and the fuel flow?",
        "TPE331 터보프롭이 고도 5,000 m에서 등가 대기속도 90 m/s, 프로펠러 추력 3,000 N으로 비행할 때의 피치각, 프로펠러 효율, 연료 "
        + "유량을 알려줘."]];
    const GROUPS = [["basic_", "Basic functions", "기본 기능"],
        ["t700_", "T700 turboshaft", "T700 터보샤프트"], ["p400_", "P400 micro turbojet", "P400 마이크로 터보제트"],
        ["tpe331_", "TPE331 turboprop", "TPE331 터보프롭"],
        ["compare_", "Comparison with published results", "문헌과 비교"]];
    const FIRST = ["simple_rotor", "geared_shafts", "rotor_outline"].concat(["static_load", "mechanism", "drive_start",
        "gear_mesh", "planetary_gear", "rotating_blade", "propeller", "hover_rotor", "wing", "engine_performance"].map(
        x => "basic_" + x));   // order of the first examples and of the basic functions
    const w = (k, x) => WORDS[k][RD.language() === "ko" ? 1 : 0].replace("%", x === undefined ? "%" : x);
    // data of an example without a name of their own: the words of their keyword
    const DATA = {
        YOUNG_MODULUS: "탄성계수", POISSON_RATIO: "푸아송비", DENSITY: "밀도", STIFFNESS: "강성", DAMPING: "감쇠", MASS: "질량",
        POLAR_INERTIA: "극관성모멘트", TRANSVERSE_INERTIA: "지름 방향 관성모멘트", INERTIA: "관성모멘트",
        OUTER_DIAMETER: "바깥지름", INNER_DIAMETER: "안지름", OUTER_RADIUS: "바깥 반지름", INNER_RADIUS: "안쪽 반지름",
        WIDTH: "폭", HEIGHT: "높이", LENGTH: "길이", RADIUS: "반지름", DIAMETER: "지름", THICKNESS: "두께", AREA: "면적",
        X: "위치", LOCATION: "위치", UNBALANCE: "불평형", CLEARANCE: "틈새", VISCOSITY: "점도", FRICTION: "마찰계수",
        CONTACT_STIFFNESS: "접촉 강성", CONTACT_DAMPING: "접촉 감쇠", TILT_STIFFNESS: "기울기 강성",
        TILT_DAMPING: "기울기 감쇠", STIFFNESS_MATRIX: "강성 행렬", DAMPING_MATRIX: "감쇠 행렬", BASE_RADII: "기초원 반지름",
        MESH_STIFFNESS: "맞물림 강성", MESH_DAMPING: "맞물림 감쇠", BACKLASH: "백래시", TRANSMISSION_ERROR: "전달 오차",
        AXIAL_STIFFNESS: "축방향 강성", SHEAR_STIFFNESS: "전단 강성", TORSIONAL_STIFFNESS: "비틀림 강성",
        BENDING_STIFFNESS: "굽힘 강성", MASS_PER_LENGTH: "단위 길이당 질량",
        MASS_MOMENTS_OF_INERTIA: "단위 길이당 관성모멘트", MASS_CENTER: "질량 중심", MASS_MATRIX: "질량 행렬",
        FORCE: "힘", MOMENT: "모멘트", TORQUE: "토크", CHORD: "시위", STATION_CHORDS: "반경별 시위", ROOT_RADIUS: "뿌리 반경",
        STATIONS: "반경 위치", PITCH: "피치각", TWIST: "비틀림각", SPEED: "속도", SPIN: "회전 속도", SPIN_SPEED: "회전 속도",
        INITIAL_SPEED: "처음 속도", VELOCITY: "속도", FUEL_FLOW: "연료 유량", POWER: "동력", THRUST: "추력",
        ALTITUDE: "고도", AIR_DENSITY: "공기 밀도", AIR_VELOCITY: "공기 속도", GRAVITY: "중력가속도"
    };
    const dataName = key => (RD.language() === "ko" && DATA[key]) ||
        key.charAt(0) + key.slice(1).toLowerCase().replace(/_/g, " ");
    const side = document.getElementById("side"), main = document.getElementById("main");
    let list = null, current = null, ended = false, talksShown = 6;
    const opened = new Map();                          // decks opened on this page, with their changes

    async function api(path, body) {
        let r;
        try {
            r = await fetch("api/" + path, body === undefined ? {} : { method: "POST", body: JSON.stringify(body) });
        } catch (e) {
            if (!ended) { ended = true; main.prepend(el("p", "error", w("gone"))); }
            throw e;
        }
        const d = await r.json();
        if (d.error && r.status !== 200) throw new Error(d.error);
        return d;
    }
    const label = d => tr(d.title) || d.name;
    const duration = s => !s ? "" : s < 100 ? w("time", Math.max(1, Math.round(s))) : w("minutes",
        (s / 60).toFixed(s < 600 ? 1 : 0));

    // ------------------------------------------------------------------------------------------ side list
    function drawSide() {
        side.textContent = "";
        const brand = el("div", "brand");
        brand.append(el("strong", "", "RotorDyn Studio"), button(w("other"), () => {
            RD.setLanguage(RD.language() === "ko" ? "en" : "ko");
            api("settings", { language: RD.language() });
            drawSide();
            if (current) draw();
        }, "quiet"));
        side.append(brand);
        const entry = (id, text, small, cls) => {
            const b = button("", () => id.startsWith("talks/") ? openTalk(id) : select(id), "entry");
            b.append(text);
            if (small) b.append(el("span", "muted " + (cls || ""), small));
            b.setAttribute("aria-current", String(current !== null && current.id === id));
            side.append(b);
        };
        if (list.assistant) {
            const start = el("div", "sidebuttons");
            start.append(button(w("ask"), () => newTalk(null), "main"));
            side.append(el("h2", "", w("words")), start);
            for (const t of list.talks.slice(0, talksShown)) entry("talks/" + t.id, t.heading,
                t.state === "working" ? w("running") : t.state === "done" ? "" : w(t.state),
                "state-" + (t.state === "working" ? "running" : t.state));
            if (list.talks.length > talksShown) side.append(button(w("others", list.talks.length - talksShown),
                () => { talksShown = 100; drawSide(); }, "quiet"));
        }
        side.append(el("h2", "", w("own")));
        const own = [...opened.values()].filter(d => d.id.startsWith("new/"));
        for (const d of own) entry(d.id, d.name, w("unsaved"));
        for (const d of list.decks) entry(d.id, d.name, d.error ? w("error") : label(d) === d.name ? "" : label(d),
            d.error ? "error" : "");
        if (!list.decks.length && !own.length) side.append(el("p", "hint muted small", w("none")));
        const tools = el("div", "sidebuttons"), file = el("input");
        file.type = "file";
        file.accept = ".rdk";
        file.hidden = true;
        file.addEventListener("change", () => { if (file.files[0]) openFile(file.files[0]); });
        tools.append(button(w("open"), () => file.click()), button(w("folder"), () => api("open", {})), file);
        side.append(tools);
        const rest = list.examples.filter(d => !GROUPS.some(g => d.name.startsWith(g[0])));
        const place = d => { const k = FIRST.indexOf(d.name); return k < 0 ? 99 : k; };
        const parts = [[w("first"), rest, false]].concat(GROUPS.map(g => [g[RD.language() === "ko" ? 2 : 1],
            list.examples.filter(d => d.name.startsWith(g[0])), !["basic_", "compare_"].includes(g[0])]));
        for (const p of parts) p[1].sort((a, b) => place(a) - place(b));
        for (const [title, decks, engine] of parts) {
            if (!decks.length) continue;
            side.append(el("h2", "", title));
            const cut = engine && decks.every(d => label(d).includes(": "));   // the heading names the engine
            for (const d of decks) entry(d.id, cut ? label(d).split(": ").slice(1).join(": ").replace(/^./,
                c => c.toUpperCase()) : label(d), duration(d.run_time));
        }
        side.append(el("h2", "", w("runs")));
        for (const r of list.runs) entry("runs/" + r.run, tr(r.info.title) || r.info.deck || r.run,
            (r.info.time || "") + " · " + w(r.state), "state-" + r.state);
        if (!list.runs.length) side.append(el("p", "hint muted small", w("noruns")));
        if (!list.assistant) side.append(el("p", "hint muted small", w("nomodel")));
    }
    async function refresh() {
        const top = side.scrollTop;
        list = await api("list");
        drawSide();
        side.scrollTop = top;
    }

    // ------------------------------------------------------------------------------------- deck and inputs
    async function select(id) {
        if (!opened.has(id)) {
            const d = await api("deck?id=" + encodeURIComponent(id));
            d.values = {};
            d.saved = d.text;
            if (id.startsWith("runs/")) {
                d.run = await api("status?run=" + encodeURIComponent(id.slice(5)));
                d.values = Object.assign({}, d.run.info && d.run.info.params);
            }
            opened.set(id, d);
        }
        current = opened.get(id);
        drawSide();
        draw();
        main.scrollTop = 0;
        check(current);
        if (current.run) follow(current);
    }
    function openFile(f) {
        f.text().then(text => {
            const d = { id: "new/" + f.name, name: f.name.replace(/\.rdk$/i, ""), text, saved: null, title: {},
                description: {}, inputs: [], parameters: [], values: {}, editing: false };
            opened.set(d.id, d);
            current = d;
            drawSide();
            draw();
            check(d);
        });
    }
    // values that differ from those of the deck
    function changes(d) {
        const out = {}, defaults = new Map(d.parameters);
        for (const k in d.values) if (d.values[k].trim() !== "" && d.values[k].trim() !== defaults.get(k)) out[k] =
            d.values[k].trim();
        return out;
    }
    let parts = {};                                     // parts of the page that change without a new page
    function draw() {
        const d = current;
        if (d.talk) return drawTalk(d);
        main.textContent = "";
        parts = {};
        const own = d.id.startsWith("decks/") || d.id.startsWith("new/");
        main.append(el("h1", "", own ? d.name : label(d)));
        if (own && label(d) !== d.name) main.append(el("p", "muted", label(d)));
        if (tr(d.description)) main.append(el("p", "", tr(d.description)));
        const work = el("div", "work"), left = el("section", "card"), right = el("section", "card");
        const fields = el("div", "fields"), rows = d.inputs.length ? d.inputs
            : d.parameters.map(p => ({ name: p[0], value: p[1], unit: "", label: {} }));
        left.append(el("h3", "", w(d.inputs.length || !rows.length ? "inputs" : "parameters")));
        const defaults = new Map(d.parameters);
        for (const x of rows) {
            const i = el("input"), id = "input_" + x.name, base = defaults.has(x.name) ? defaults.get(x.name) : x.value;
            const name = el("label", "", tr(x.label) || x.name);
            name.htmlFor = id;
            name.title = x.name;
            i.id = id;
            i.type = "text";
            i.spellcheck = false;
            i.value = d.values[x.name] !== undefined ? d.values[x.name] : base;
            const mark = () => i.classList.toggle("changed", i.value.trim() !== base);
            mark();
            i.addEventListener("input", () => { d.values[x.name] = i.value; mark(); later(d); });
            i.addEventListener("keydown", e => { if (e.key === "Enter") run(d); });
            fields.append(name, i, el("span", "unit", RD.unit(x.unit)));
        }
        if (rows.length) left.append(fields); else left.append(el("p", "muted small", w("noinputs")));
        const actions = el("div", "actions");
        parts.run = button(w("run"), () => run(d), "main");
        actions.append(parts.run, el("span", "muted small", duration(d.run_time)));
        left.append(actions);
        const more = el("div", "actions");
        more.style.marginTop = "10px";
        if (rows.length) more.append(button(w("restore"), () => { d.values = {}; draw(); check(d); }, "quiet"));
        more.append(button(d.editing ? w("hide") : w("edit"), () => { d.editing = !d.editing; draw(); }, "quiet"),
            button(w("saveas"), () => saveAs(d), "quiet"));
        if (list.assistant) more.append(button(w("change"), () => newTalk(d), "quiet"));
        left.append(more);
        parts.message = el("div");
        left.append(parts.message);
        right.append(el("h3", "", w("model")));
        parts.model = el("div");
        parts.modelCard = right;
        right.append(parts.model);
        work.append(left, right);
        main.append(work);
        if (d.editing) main.append(editor(d));
        parts.result = el("div");
        main.append(parts.result);
        drawModel(d);
        drawResult(d);
    }
    function drawModel(d) {
        if (d !== current) return;
        parts.model.textContent = "";
        parts.message.textContent = "";
        if (d.model && d.model.picture) {
            const p = RD.picture(d.model.picture);
            p.className = "";
            parts.model.append(p);
            p.redraw();
        }
        if (d.model) {
            if (d.model.summary) parts.model.append(el("p", "muted small", d.model.summary));
            for (const n of d.model.notes.slice(0, 5)) parts.model.append(el("p", "muted small", n));
        }
        if (d.checking) parts.model.append(el("p", "muted small", w("checking")));
        parts.modelCard.hidden = !!d.model && !parts.model.hasChildNodes();   // engine analyses have no model
        if (d.error) {
            const text = d.error.trim().replace(/^error: /, ""), box = el("div", "message error", text);
            const m = /^([^:]+):(\d+): /.exec(text);
            if (m && m[1] === d.name + ".rdk") box.append(button(w("line", m[2]),
                () => goTo(d, Number(m[2])), "quiet"));
            parts.message.append(box);
        }
    }

    // reads the model with the present values: picture, or the message of the error
    let timer = 0;
    function later(d) {
        clearTimeout(timer);
        timer = setTimeout(() => check(d), 500);
    }
    async function check(d) {
        clearTimeout(timer);
        d.checking = true;
        const mine = d.count = (d.count || 0) + 1;
        const slow = setTimeout(() => drawModel(d), 400);
        const r = await api("check", { name: d.name, text: d.text, params: changes(d) });
        clearTimeout(slow);
        if (mine !== d.count || r.replaced) return;
        d.checking = false;
        d.error = r.error || "";
        if (r.report) {
            d.model = r.report;
            if (d.id.startsWith("new/") || d.text !== d.saved) card(d);
        }
        drawModel(d);
    }
    // title and inputs of a changed text, from the report of its model
    function card(d) {
        const m = d.model, names = JSON.stringify(m.inputs.map(i => [i.name, i.label, i.unit]));
        if (d.names === names && tr(d.title) === tr(m.title)) return;
        d.names = names;
        d.title = m.title;
        d.description = m.description;
        const known = new Map(d.parameters);
        d.parameters = m.params.map(p => [p[0], known.has(p[0]) ? known.get(p[0]) : String(p[1])]);
        d.inputs = m.inputs.map(i => ({ name: i.name, unit: i.unit, label: i.label, value: String(i.value) }));
        if (d === current && !(document.activeElement && document.activeElement.tagName === "TEXTAREA")) draw();
    }

    // ------------------------------------------------------------------------------------- editor and files
    function editor(d) {
        const card = el("section", "card"), head = el("div", "cardhead"), tools = el("div"), t = el("textarea", "deck");
        card.style.marginTop = "14px";
        head.append(el("h3", "", d.name + ".rdk"), tools);
        if (d.id.startsWith("decks/")) tools.append(button(w("save"), () => save(d, d.name, true)));
        tools.append(" ", button(w("saveas"), () => saveAs(d)));
        t.value = d.text;
        t.spellcheck = false;
        t.setAttribute("aria-label", d.name);
        t.addEventListener("input", () => { d.text = t.value; later(d); });
        t.addEventListener("keydown", e => {
            if (e.key !== "Tab" || e.shiftKey || e.ctrlKey) return;
            e.preventDefault();
            t.setRangeText("    ", t.selectionStart, t.selectionEnd, "end");
            t.dispatchEvent(new Event("input"));
        });
        card.append(head, t);
        parts.editor = t;
        return card;
    }
    function goTo(d, line) {
        if (!d.editing) { d.editing = true; draw(); }
        const t = parts.editor, before = d.text.split("\n").slice(0, line - 1).join("\n").length + (line > 1 ? 1 : 0);
        const end = d.text.indexOf("\n", before);
        t.scrollIntoView({ block: "center" });
        t.focus();
        t.setSelectionRange(before, end < 0 ? d.text.length : end);
        t.scrollTop = Math.max(0, (line - 8) * 19.5);
    }
    async function save(d, name, replace) {
        const r = await api("save", { name, text: d.text, params: changes(d), replace: !!replace });
        if (r.exists) return false;
        opened.delete(d.id);
        opened.delete(r.id);
        await refresh();
        await select(r.id);
        return true;
    }
    function saveAs(d) {
        const box = el("dialog"), i = el("input"), note = el("p", "small error"), row = el("div", "actions");
        let replace = false;
        i.type = "text";
        i.value = d.id.startsWith("decks/") || d.id.startsWith("new/") ? d.name : d.name + "_1";
        const ok = button(w("save"), async () => {
            try {
                if (await save(d, i.value.trim(), replace)) box.close();
                else { note.textContent = w("replace"); ok.textContent = w("yes"); replace = true; }
            } catch (e) { note.textContent = e.message; }
        }, "main");
        i.addEventListener("input", () => { replace = false; note.textContent = ""; ok.textContent = w("save"); });
        i.addEventListener("keydown", e => { if (e.key === "Enter") ok.click(); });
        row.append(ok, button(w("cancel"), () => box.close()));
        box.append(el("label", "", w("name")), i, note, row);
        box.addEventListener("close", () => box.remove());
        document.body.append(box);
        box.showModal();
        i.select();
    }

    // -------------------------------------------------------------------------------------------- runs
    async function run(d) {
        if (d.run && d.run.state === "running") return;
        parts.run.disabled = true;
        try {
            const r = await api("run", { name: d.name, text: d.text, params: changes(d) });
            d.report = null;
            d.run = { run: r.run, state: "running", seconds: 0, output: "", info: { run_time: d.run_time } };
            follow(d);
            refresh();
        } catch (e) {
            d.error = e.message;
            drawModel(d);
            parts.run.disabled = false;
        }
    }
    async function follow(d) {
        const name = d.run.run;
        drawResult(d);
        for (let k = 0; d.run && d.run.run === name; ++k) {
            const s = await api("status?run=" + encodeURIComponent(name));
            if (!d.run || d.run.run !== name) return;
            const before = d.run.state;
            d.run = s;
            if (s.state === "done" && !d.report) d.report = await api("report?run=" + encodeURIComponent(name));
            drawResult(d);
            if (s.state !== "running") {
                if (before === "running") refresh();
                return;
            }
            await new Promise(r => setTimeout(r, k < 10 ? 250 : 1000));
        }
    }
    function drawResult(d) {
        if (d !== current) return;
        const r = d.run, box = parts.result;
        parts.run.disabled = !!r && r.state === "running";
        if (!r) { box.textContent = ""; return; }
        if (r.state === "running") {
            if (!parts.bar) {
                box.textContent = "";
                const card = el("section", "card"), bar = el("div", "progress"), head = el("div", "cardhead");
                card.style.marginTop = "14px";
                parts.time = el("h3");
                head.append(parts.time, button(w("stop"), () => api("stop", { run: d.run.run })));
                parts.bar = el("div");
                bar.append(parts.bar);
                parts.output = el("pre");
                card.append(head, bar, parts.output);
                box.append(card);
            }
            const expected = r.info && r.info.run_time;
            parts.time.textContent = w("running") + "  " + w("elapsed", Math.round(r.seconds)) + (expected
                ? " " + w("of", Math.round(expected)) : "");
            parts.bar.parentNode.classList.toggle("unknown", !expected);
            if (expected) parts.bar.style.width = Math.min(97, 100 * r.seconds / expected) + "%";
            parts.output.textContent = r.output;
            parts.output.scrollTop = parts.output.scrollHeight;
            return;
        }
        parts.bar = null;
        box.textContent = "";
        const head = el("div", "head"), tools = el("div", "actions");
        head.style.margin = "26px 0 6px";
        const title = el("h2", "", w("results"));
        title.style.margin = "0";
        head.append(title, tools);
        const base = "runs/" + encodeURIComponent(r.run) + "/";
        if (d.report) tools.append(button(w("page"), () => window.open(base + "report.html", "_blank")));
        tools.append(button(w("files"), () => api("open", { run: r.run })));
        box.append(head);
        if (d.report) {
            const root = el("div");
            box.append(root);
            RD.showReport(root, d.report, { embedded: true, base });
        } else {
            box.append(el("p", r.state === "failed" ? "error" : "", w(r.state)), el("pre", "", r.output));
        }
    }

    // ------------------------------------------------------------------------------------- requests in words
    const talks = new Map();                           // conversations opened on this page
    const reports = new Map();                         // of their runs
    let model = null, polling = false;                 // state of the language model

    function newTalk(deck) {
        const t = { id: "talks/new", talk: true, events: [], state: "new", draft: "", deck };
        talks.set(t.id, t);
        openTalk(t.id);
    }
    function openTalk(id) {
        if (!talks.has(id)) talks.set(id, { id, talk: true, events: [], state: "", draft: "", deck: null });
        current = talks.get(id);
        drawSide();
        draw();
        main.scrollTop = 0;
        if (id !== "talks/new") return void followTalk(current);
        parts.text.focus();
        loadModel();
    }
    async function loadModel() {                       // the model is loaded while the user writes
        if (polling) return;
        polling = true;
        model = await api("model", {});
        drawModelState();
        while (model.state === "loading" || model.state === "off") {
            await new Promise(r => setTimeout(r, 1000));
            model = await api("model");
            drawModelState();
        }
        polling = false;
    }
    const noStart = text => {                          // the language model did not start
        const box = el("div", "error message");
        box.append(el("p", "", w("nostart")), el("pre", "", text.trim()));
        return box;
    };
    function drawModelState() {
        if (!current || !current.talk || !model) return;
        const p = parts.modelState, small = model.memory > 0 && model.memory < 0.8 * model.gigabytes;
        if (model.state === "failed") return p.replaceChildren(noStart(model.message));
        p.textContent = model.state === "loading" || model.state === "off" ? w("loading") + " ... " + w("elapsed",
            Math.round(model.seconds)) : [model.name, model.device || w("processor"), w("local")].join(" · ");
        if (small) p.textContent += " " + w("memory", Math.round(0.8 * model.gigabytes));
    }
    async function sendTalk(t) {
        const text = parts.text.value.trim();
        if (!text || t.state === "working" || parts.send.disabled) return;
        const q = { text }, d = t.deck;
        if (t.id !== "talks/new") q.id = t.id.slice(6);
        if (d) q.deck = { name: d.name, title: label(d), text: d.text, params: changes(d) };
        parts.send.disabled = true;
        try {
            const r = await api("talk", q);
            if (t.id === "talks/new") {
                talks.delete(t.id);
                t.id = "talks/" + r.id;
                talks.set(t.id, t);
            }
            t.draft = "";
            t.deck = null;
            t.state = "working";
            t.phase = "loading";
            draw();
            refresh();
            followTalk(t);
        } catch (e) {
            parts.sendError.textContent = e.message;
            parts.send.disabled = false;
        }
    }
    async function followTalk(t) {
        if (t.following) return;
        t.following = true;
        const before = t.state;
        try {
            for (;;) {
                const s = await api("talk?id=" + encodeURIComponent(t.id.slice(6)) + "&after=" + t.events.length);
                const news = s.events.length > 0 || s.state !== t.state;
                t.events.push(...s.events);
                Object.assign(t, { state: s.state, phase: s.phase, detail: s.detail, partial: s.partial,
                    seconds: s.seconds, heading: s.heading });
                if (t === current) {
                    if (news) drawEvents(t);
                    drawPhase(t);
                }
                if (s.state !== "working") break;
                await new Promise(r => setTimeout(r, 400));
            }
        } finally { t.following = false; }
        if (before !== "working") return;
        refresh();
        loadModel();                                   // its device can be another one now
    }
    function drawTalk(t) {
        main.textContent = "";
        parts = {};
        main.append(el("h1", "", w("words")));
        const box = el("div", "talk");
        if (t.id === "talks/new" && !t.deck) {
            box.append(el("p", "", w("intro")));
        }
        parts.events = el("div");
        parts.phase = el("div", "phase");
        parts.phase.hidden = true;
        const compose = el("div", "compose"), row = el("div", "actions");
        if (t.deck) compose.append(el("p", "small", w("about") + ": " + label(t.deck)));
        parts.text = el("textarea");
        parts.text.rows = t.id === "talks/new" ? 6 : 3;
        parts.text.placeholder = w(t.id === "talks/new" ? "write" : "more");
        parts.text.setAttribute("aria-label", parts.text.placeholder);
        parts.text.value = t.draft;
        parts.text.addEventListener("input", () => { t.draft = parts.text.value; });
        parts.text.addEventListener("focus", loadModel);
        parts.text.addEventListener("keydown", e => {
            if (e.key !== "Enter" || e.shiftKey || e.isComposing) return;
            e.preventDefault();
            sendTalk(t);
        });
        parts.send = button(w("send"), () => sendTalk(t), "main");
        parts.sendError = el("p", "error small");
        parts.modelState = el("div", "muted small");
        row.append(parts.send, el("span", "muted small", w("keys")));
        compose.append(parts.text, row, parts.sendError, parts.modelState);
        box.append(parts.events, parts.phase, compose);
        if (t.id === "talks/new" && !t.deck) {
            box.append(el("h2", "", w("such")));
            for (const s of SUCH) {
                const text = s[RD.language() === "ko" ? 1 : 0];
                box.append(button(text, () => { parts.text.value = t.draft = text; parts.text.focus(); }, "such"));
            }
        }
        parts.result = el("div");
        main.append(box, parts.result);
        drawEvents(t);
        drawPhase(t);
        drawModelState();
    }
    const PHASES = { loading: "loading", reading: "reading", thinking: "thinking", writing: "writing",
        checking: "checkdeck", running: "rundeck", looking: "looking", answering: "answering" };
    function drawPhase(t) {
        const working = t.state === "working", box = parts.phase;
        parts.send.disabled = working;
        box.hidden = !working;
        if (!working) return;
        if (!box.firstChild) {
            const bar = el("div", "progress unknown"), head = el("div", "cardhead");
            bar.append(el("div"));
            head.append(el("span"), button(w("stop"), () => api("talk/stop", { id: t.id.slice(6) })));
            box.append(head, bar, el("div", "answer"));
        }
        const name = t.phase === "writing" && WORDS[t.detail] ? t.detail : PHASES[t.phase] || "thinking";
        box.querySelector("span").textContent = w(name)
            + (t.phase === "reading" && t.detail ? " " + t.detail + " %" : "")
            + " · " + w("elapsed", Math.round(t.seconds || 0));
        const text = box.querySelector(".answer");
        if (text.dataset.text !== (t.partial || "")) {
            text.dataset.text = t.partial || "";
            text.textContent = "";
            if (t.partial) text.append(markdown(t.partial));
        }
    }
    const TOOLS = { write_deck: "wrote", change_deck: "changed", run_deck: "again2", start_from_example: "copied",
        read_results: "looked", read_manual: "manual", search_manual: "manual", read_example: "example" };
    function drawEvents(t) {
        const box = parts.events;
        box.textContent = "";
        let steps = null, last = null;  // lines of the work, and the last run, since the message of the user
        const done = () => {
            if (last) box.append(runCard(last));
            last = null;
            if (steps) steps.firstChild.textContent = w("steps", steps.childNodes.length - 1);
            steps = null;
        };
        const line = (text, cls) => {
            if (!steps) {
                steps = el("details", "steps");
                steps.append(el("summary"));
                steps.open = false;
                box.append(steps);
            }
            const p = el("div", "small " + (cls || "muted"));
            p.append(text);
            steps.append(p);
            steps.firstChild.textContent = w("steps", steps.childNodes.length - 1);
            return p;
        };
        for (const e of t.events) {
            if (e.type === "user") { done(); box.append(el("div", "said", e.text)); }
            else if (e.type === "note") line(e.text, "");
            else if (e.type === "restart") line(w("restarted"), "");
            else if (e.type === "step") line((e.good ? w(TOOLS[e.tool] || "looked") : w("mistake")) + ": " + e.text);
            else if (e.type === "run") {
                if (e.state === "done") last = e;
                line(w("ran") + ": " + e.title + ", " + w(e.state) + ", " + w("elapsed", e.seconds.toFixed(1)));
            } else if (e.type === "answer") {
                done();
                const a = el("div", "answer card");
                a.append(markdown(e.text));
                const kind = e.computed === false ? "proposed" : "unknown";
                if (e.unknown.length) a.append(el("p", "muted small", w(kind, e.unknown.join(", "))));
                const off = e.conversions || [];
                if (off.length) a.append(el("p", "muted small", w("conversions", off.join(", "))));
                box.append(a);
            } else if (e.type === "error") {
                done();
                box.append(e.text.startsWith("start\n") ? noStart(e.text.slice(6))
                    : el("p", "error message", e.text === "steps" ? w("toomany") : e.text));
            }
        }
        done();
        if (t.state === "stopped") box.append(el("p", "muted", w("ended")));
        const runs = t.events.filter(e => e.type === "run" && e.state === "done");
        parts.result.textContent = "";
        if (runs.length && t.state !== "working") showRun(t, runs[runs.length - 1].run);
    }
    const reportOf = run => {
        if (!reports.has(run)) reports.set(run, api("report?run=" + encodeURIComponent(run)));
        return reports.get(run);
    };
    function runCard(e) {
        const card = el("section", "card runcard"), head = el("div", "cardhead"), body = el("div", "work"),
            values = el("div"), picture = el("div");
        head.append(el("h3", "", e.title), button(w("openrun"), () => select("runs/" + e.run), "quiet"));
        const groups = [["user", "given"], ["assumed", "assumed"], ["computed", "computed"], ["", "fromexample"],
            ["setting", "setting"]];
        for (const [kind, name] of groups) {
            const rows = e.values.filter(v => v.kind === kind);
            if (!rows.length) continue;
            const table = el("table"), part = el(kind === "setting" ? "details" : "div");
            part.append(el(kind === "setting" ? "summary" : "h4", "", w(name)), table);
            for (const v of rows) {
                const r = el("tr"), names = el("td", "text",
                    v.name.startsWith("@") ? dataName(v.name.slice(1)) : tr(v.label) || v.name);
                if (v.reason) names.append(el("span", "muted small", v.reason));
                r.append(names, el("td", "", v.value + (v.unit && v.unit !== "-" ? " " + RD.unit(v.unit) : "")));
                table.append(r);
            }
            values.append(part);
        }
        body.append(values, picture);
        card.append(head, body);
        reportOf(e.run).then(r => {
            if (!r.picture) return;
            const p = RD.picture(r.picture);
            p.className = "";
            picture.append(p);
            p.redraw();
        }).catch(() => { });                           // the folder of the run is gone
        return card;
    }
    async function showRun(t, run) {
        const box = parts.result;
        let r;
        try { r = await reportOf(run); } catch (e) { return; }
        if (t !== current || box !== parts.result || box.hasChildNodes()) return;
        const root = el("div"), title = el("h2", "", w("results"));
        box.append(title, root);
        RD.showReport(root, r, { embedded: true, base: "runs/" + encodeURIComponent(run) + "/" });
    }

    // text with the simple marks of Markdown: headings, lists, tables, bold and code
    function markdown(text) {
        const root = el("div", "md"), lines = text.replace(/\r/g, "").split("\n");
        const inline = (to, s) => {
            for (const part of s.split(/(\*\*[^*]+\*\*|`[^`]+`)/)) {
                if (/^\*\*[^*]+\*\*$/.test(part)) to.append(el("strong", "", part.slice(2, -2)));
                else if (/^`[^`]+`$/.test(part)) to.append(el("code", "", part.slice(1, -1)));
                else if (part) to.append(part);
            }
            return to;
        };
        const cells = s => s.trim().replace(/^\||\|$/g, "").split("|").map(c => c.trim());
        let lists = [], para = null;                   // open lists, the innermost one last
        for (let k = 0; k < lines.length; ++k) {
            const s = lines[k], item = /^(\s*)([-*•]|\d+[.)])\s+(.*)$/.exec(s), head = /^#{1,6}\s+(.*)$/.exec(s);
            if (item && !/^\s*(\*\*|---)/.test(s)) {
                const depth = item[1].length, kind = /\d/.test(item[2]) ? "ol" : "ul";
                while (lists.length && lists[lists.length - 1].depth > depth) lists.pop();
                if (!lists.length || lists[lists.length - 1].depth < depth) {
                    const list = el(kind), parent = lists.length ? lists[lists.length - 1].list.lastChild : root;
                    parent.append(list);
                    lists.push({ depth, list });
                }
                lists[lists.length - 1].list.append(inline(el("li"), item[3]));
                para = null;
                continue;
            }
            if (/^\s*\|/.test(s) && k + 1 < lines.length && /^[\s|:-]+$/.test(lines[k + 1])) {
                const table = el("table"), top = el("tr"), scroll = el("div", "scroll");
                for (const c of cells(s)) top.append(inline(el("th", "text"), c));
                table.append(top);
                for (k += 2; k < lines.length && /^\s*\|/.test(lines[k]); ++k) {
                    const r = el("tr");
                    for (const c of cells(lines[k])) r.append(inline(el("td", "text"), c));
                    table.append(r);
                }
                --k;
                scroll.append(table);
                root.append(scroll);
                lists = [];
                para = null;
                continue;
            }
            if (!s.trim() || /^\s*(---+|\*\*\*+)\s*$/.test(s)) {
                para = null;
                if (!s.trim()) lists = lists.slice(0, 0);
                continue;
            }
            lists = [];
            if (head) { root.append(inline(el("h4"), head[1])); para = null; continue; }
            if (para) para.append(el("br"));
            else { para = el("p"); root.append(para); }
            inline(para, s.trim());
        }
        return root;
    }

    // -------------------------------------------------------------------------------------------- start
    for (const kind of ["dragover", "dragleave", "drop"])
        document.addEventListener(kind, e => {
            e.preventDefault();
            document.body.classList.toggle("drop", kind === "dragover");
            if (kind === "drop" && e.dataTransfer.files[0]) openFile(e.dataTransfer.files[0]);
        });
    new EventSource("api/alive").onopen = () => { ended = false; };
    (async () => {
        list = await api("list");
        if (list.settings.language) RD.setLanguage(list.settings.language);
        drawSide();
        const first = list.examples.find(d => d.name === FIRST[0]) || list.examples[0] || list.decks[0];
        if (first) select(first.id);
    })();
})();
