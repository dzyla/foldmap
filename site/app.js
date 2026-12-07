// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Dawid Zyla. Additional terms (AGPL-3.0 section 7(b)): see NOTICE.
(function () {
  const data = JSON.parse(document.getElementById('site-data').textContent);
  const $ = id => document.getElementById(id);
  const el = (tag, props = {}, kids = []) => {
    const n = Object.assign(document.createElement(tag), props);
    kids.forEach(k => n.append(k));
    return n;
  };
  const SWATCH = {  // a colour per theme for the list
    publication: '#0072b2', journal: '#332288', print: '#8c8c8c', minimal: '#ffffff', presentation: '#e69f00',
    cartoon: '#ee6677', richardson: '#c8414b', rainbow: 'linear-gradient(90deg,#30123b,#28bceb,#a4fc3c,#fb8022,#7a0403)',
    shaded: 'linear-gradient(90deg,#9fc9ef,#0b4f86)', trace: 'linear-gradient(90deg,#cfe4f6,#0072b2)',
    flexibility: 'linear-gradient(90deg,#4575b4,#ffffbf,#d73027)', hydropathy: 'linear-gradient(90deg,#01665e,#f5f5f5,#8c510a)',
    goodsell: '#a6cee3', alphafold: 'linear-gradient(90deg,#ff7d45,#ffdb13,#65cbf3,#0053d6)',
    conservation: 'linear-gradient(90deg,#10c8d1,#ffffff,#a02560)', blueprint: '#0d2a4a',
  };

  // ---- light / dark
  const root = document.documentElement;
  try { const saved = localStorage.getItem('foldmap-theme'); if (saved) root.dataset.theme = saved; } catch (e) { /* private mode */ }
  $('mode-toggle').onclick = () => {
    const dark = root.dataset.theme ? root.dataset.theme === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches;
    root.dataset.theme = dark ? 'light' : 'dark';
    try { localStorage.setItem('foldmap-theme', root.dataset.theme); } catch (e) { /* private mode */ }
  };

  // ---- copy buttons
  document.addEventListener('click', ev => {
    const b = ev.target.closest('.copy');
    if (!b) return;
    const text = (b.dataset.copy ? $(b.dataset.copy) : b.previousElementSibling).textContent;
    navigator.clipboard && navigator.clipboard.writeText(text).then(() => {
      const before = b.textContent;
      b.textContent = 'copied'; b.classList.add('done');
      setTimeout(() => { b.textContent = before; b.classList.remove('done'); }, 1200);
    });
  });

  // ---- theme playground
  const state = { structure: data.structures[0] && data.structures[0].id, theme: 'publication' };
  if (!data.themes.some(t => t.name === state.theme) && data.themes[0]) state.theme = data.themes[0].name;
  const chips = $('structure-chips'), list = $('theme-list');
  data.structures.forEach(s => {
    const c = el('button', { className: 'chip', role: 'tab' }, [s.title, el('small', { textContent: s.id })]);
    c.title = s.note;
    c.onclick = () => { state.structure = s.id; showTheme(); };
    c.dataset.id = s.id;
    chips.append(c);
  });
  data.themes.forEach(t => {
    const sw = el('span', { className: 'sw' });
    sw.style.background = SWATCH[t.name] || '#999';
    if (t.name === 'minimal') sw.style.border = '1px solid #999';
    const b = el('button', { className: 'theme-item', role: 'option' }, [sw, t.name]);
    b.dataset.name = t.name;
    b.onclick = () => { state.theme = t.name; showTheme(); };
    list.append(b);
  });
  function showTheme() {
    const s = data.structures.find(x => x.id === state.structure);
    if (!s) return;
    let theme = state.theme;
    if (!s.figures[theme]) theme = 'publication';  // e.g. conservation is only drawn for ubiquitin
    const t = data.themes.find(x => x.name === theme);
    chips.querySelectorAll('.chip').forEach(c => c.setAttribute('aria-selected', c.dataset.id === s.id));
    list.querySelectorAll('.theme-item').forEach(b => {
      b.setAttribute('aria-selected', b.dataset.name === theme);
      b.disabled = !s.figures[b.dataset.name];
      b.style.opacity = b.disabled ? .4 : 1;
    });
    const panel = $('theme-panel'), img = $('theme-img');
    panel.classList.add('loading');
    panel.classList.toggle('dark', !!t.dark);
    img.onload = () => panel.classList.remove('loading');
    img.src = s.figures[theme];
    img.alt = `${s.title} (${s.id}) in the ${theme} theme`;
    $('theme-name').textContent = theme;
    $('theme-note').textContent = t.note;
    const extra = theme === 'conservation' ? ' --msa family.fasta' : '';
    $('theme-cmd').textContent = `foldmap plot ${s.id} --theme ${theme}${extra} -o ${s.id}.svg`;
  }
  showTheme();

  // ---- modes
  const tabs = $('mode-tabs'), body = $('mode-body');
  function showMode(key) {
    const m = data.modes.find(x => x.key === key);
    tabs.querySelectorAll('.tab').forEach(t => t.setAttribute('aria-selected', t.dataset.key === key));
    body.replaceChildren(
      el('div', { className: 'mode-text' }, [el('h3', { textContent: m.title }), el('p', { textContent: m.text })]),
      el('div', { className: 'mode-panels' + (m.panels.length > 1 ? ' two' : '') }, m.panels.map(p => {
        const fp = el('div', { className: 'figure-panel' + (p.dark ? ' dark' : '') },
                      [el('img', { src: p.src, alt: p.caption, loading: 'lazy' })]);
        const cmd = el('div', { className: 'cmd' }, [el('code', { textContent: p.command }),
                                                   el('button', { className: 'copy', textContent: 'copy' })]);
        return el('figure', {}, [fp, el('figcaption', { textContent: p.caption }), cmd]);
      })),
    );
  }
  data.modes.forEach(m => {
    const t = el('button', { className: 'tab', role: 'tab', textContent: m.title });
    t.dataset.key = m.key;
    t.onclick = () => showMode(m.key);
    tabs.append(t);
  });
  if (data.modes.length) showMode(data.modes[0].key);

  // ---- sequence views
  const grid = $('sequence-grid');
  data.sequences.forEach(s => grid.append(el('figure', {}, [
    el('div', { className: 'figure-panel' }, [el('img', { src: s.src, alt: s.caption, loading: 'lazy' })]),
    el('figcaption', { textContent: s.caption }),
    el('div', { className: 'cmd' }, [el('code', { textContent: s.command }), el('button', { className: 'copy', textContent: 'copy' })]),
  ])));
  if (!data.sequences.length) $('sequence').hidden = true;

  // ---- explorers: loaded when the section is first seen
  const frame = $('explorer'), echips = $('explorer-chips');
  function showExplorer(id) {
    const x = data.explorers.find(e => e.id === id);
    echips.querySelectorAll('.chip').forEach(c => c.setAttribute('aria-selected', c.dataset.id === id));
    frame.src = x.src;
    $('explorer-open').href = x.src;
  }
  data.explorers.forEach(x => {
    const c = el('button', { className: 'chip' }, [x.title, el('small', { textContent: x.id })]);
    c.dataset.id = x.id;
    c.onclick = () => showExplorer(x.id);
    echips.append(c);
  });
  if (data.explorers.length) {
    new IntersectionObserver((entries, obs) => {
      if (entries.some(e => e.isIntersecting)) { showExplorer(data.explorers[0].id); obs.disconnect(); }
    }, { rootMargin: '300px' }).observe($('explore'));
  }
  // ---- validation numbers, from docs/validation/unseen20k (build_site._validation)
  const v = data.validation || {};
  document.querySelectorAll('[data-v]').forEach(n => { if (v[n.dataset.v] !== undefined) n.textContent = v[n.dataset.v]; });
  document.querySelectorAll('[data-rho]').forEach(n => { n.style.left = (100 * parseFloat(v[n.dataset.rho] || 0)) + '%'; });
  if (!v.entries) $('evidence').hidden = true;

  // ---- assemblies
  const show = $('showcase');
  (data.showcase || []).forEach(x => show.append(el('figure', {}, [
    el('a', { className: 'zoom', href: x.src, target: '_blank', rel: 'noopener' },
      [el('div', { className: 'figure-panel' }, [el('img', { src: x.src, alt: x.caption, loading: 'lazy' })])]),
    el('figcaption', { textContent: x.caption + ' (' + x.id + ')' }),
    el('div', { className: 'cmd' }, [el('code', { textContent: x.command }), el('button', { className: 'copy', textContent: 'copy' })]),
  ])));
  if (!(data.showcase || []).length) $('assemblies').hidden = true;

  // ---- hero: every element slides from where the 3D projection puts it to where the figure draws it
  const NS = 'http://www.w3.org/2000/svg';
  const svgEl = (tag, attrs = {}) => { const n = document.createElementNS(NS, tag); for (const k in attrs) n.setAttribute(k, attrs[k]); return n; };
  const msvg = $('morph-svg'), slider = $('morph-t'), playBtn = $('morph-play');
  let mimg = null;
  const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
  const morphs = data.morphs || [];
  let cur = null, raf = 0, shapes = [];
  const lerp = (a, b, t) => a + (b - a) * t;
  const ease = t => t < .5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2;
  const smooth = (a, b, t) => { const x = Math.min(1, Math.max(0, (t - a) / (b - a))); return x * x * (3 - 2 * x); };
  const geom = ends => {  // centre, angle, length of a segment
    const [[x1, y1], [x2, y2]] = ends;
    return { cx: (x1 + x2) / 2, cy: (y1 + y2) / 2, a: Math.atan2(y2 - y1, x2 - x1), len: Math.hypot(x2 - x1, y2 - y1) };
  };
  function setMorph(m) {
    cur = m;
    morphChips.querySelectorAll('.chip').forEach(c => c.setAttribute('aria-selected', c.dataset.id === m.id));
    // the view holds both the projection and the figure (the figure's SVG keeps its own coordinates inside it)
    const pts = [[0, 0], [m.viewBox[2], m.viewBox[3]]];
    m.elements.forEach(e => pts.push(...e.from, ...e.to));
    m.trace.forEach(run => pts.push(...run));
    const pad = 12, xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
    const x0 = Math.min(...xs) - pad, y0 = Math.min(...ys) - pad;
    msvg.setAttribute('viewBox', [x0, y0, Math.max(...xs) + pad - x0, Math.max(...ys) + pad - y0].join(' '));
    msvg.setAttribute('preserveAspectRatio', 'xMidYMid meet');
    msvg.replaceChildren();
    mimg = svgEl('image', { href: m.src, x: 0, y: 0, width: m.viewBox[2], height: m.viewBox[3] });
    const gTrace = svgEl('g'), gLinks = svgEl('g'), gEls = svgEl('g'), gLab = svgEl('g');
    m.trace.forEach(run => gTrace.append(svgEl('polyline', { class: 'trace', points: run.map(p => p.join(',')).join(' ') })));
    shapes = m.elements.map(e => {
      const g0 = geom(e.from), g1 = geom(e.to);
      let da = g1.a - g0.a; da = Math.atan2(Math.sin(da), Math.cos(da));  // the shorter way round
      const body = svgEl(e.kind === 'E' ? 'polygon' : 'rect', { class: 'el-' + e.kind });
      const lab = svgEl('text', { class: 'lab' }); lab.textContent = e.label || '';
      gEls.append(body); gLab.append(lab);
      return { e, g0, g1, da, body, lab };
    });
    const links = [];  // a line from each element's C end to the next element's N end in the same chain
    for (let i = 0; i + 1 < shapes.length; i++) {
      if (shapes[i].e.chain !== shapes[i + 1].e.chain) continue;
      const l = svgEl('line', { class: 'link' }); gLinks.append(l); links.push([shapes[i], shapes[i + 1], l]);
    }
    cur.links = links;
    msvg.append(gTrace, gLinks, gEls, gLab, mimg);
    cur.gTrace = gTrace; cur.gLinks = gLinks; cur.gEls = gEls; cur.gLab = gLab;
    $('morph-label').textContent = '';
    draw(slider.value / 1000);
  }
  function draw(t) {
    if (!cur) return;
    const k = ease(Math.min(1, t / .86));  // elements arrive at 86%, then the drawn figure takes over
    const ends = {};
    shapes.forEach(s => {
      const cx = lerp(s.g0.cx, s.g1.cx, k), cy = lerp(s.g0.cy, s.g1.cy, k);
      const a = s.g0.a + s.da * k, len = Math.max(4, lerp(s.g0.len, s.g1.len, k)), w = s.e.width * lerp(.45, s.e.kind === 'E' ? .8 : .7, k);
      const deg = a * 180 / Math.PI, ux = Math.cos(a), uy = Math.sin(a);
      if (s.e.kind === 'E') {
        const head = Math.min(len * .45, w * 1.1), h = w / 2, H = w * .95;
        const pts = [[-len / 2, -h], [len / 2 - head, -h], [len / 2 - head, -H], [len / 2, 0], [len / 2 - head, H], [len / 2 - head, h], [-len / 2, h]];
        s.body.setAttribute('points', pts.map(p => p.join(',')).join(' '));
      } else {
        s.body.setAttribute('x', -len / 2); s.body.setAttribute('y', -w / 2);
        s.body.setAttribute('width', len); s.body.setAttribute('height', w); s.body.setAttribute('rx', w / 2);
      }
      s.body.setAttribute('transform', `translate(${cx},${cy}) rotate(${deg})`);
      s.lab.setAttribute('x', cx); s.lab.setAttribute('y', cy);
      ends[s.e.id] = { n: [cx - ux * len / 2, cy - uy * len / 2], c: [cx + ux * len / 2, cy + uy * len / 2] };
    });
    cur.links.forEach(([a, b, l]) => {
      const p = ends[a.e.id].c, q = ends[b.e.id].n;
      l.setAttribute('x1', p[0]); l.setAttribute('y1', p[1]); l.setAttribute('x2', q[0]); l.setAttribute('y2', q[1]);
    });
    cur.gTrace.style.opacity = 1 - smooth(0, .45, t);
    cur.gLinks.style.opacity = smooth(.2, .6, t) * (1 - smooth(.86, 1, t));
    const fig = smooth(.86, 1, t);
    cur.gEls.style.opacity = 1 - fig; cur.gLab.style.opacity = 1 - fig;
    mimg.style.opacity = fig;
    $('morph-label').textContent = t < .05
      ? cur.title + ': each element where the 3D structure puts it, seen through the frame foldmap chose. They overlap.'
      : t > .95 ? cur.title + ': the foldmap figure. Each element moved only as far as needed to clear the others, and every loop is routed.'
      : cur.title + ': moving elements out of each other’s way.';
  }
  // playback: a loop of hold (projection), move, hold (figure). Time runs only while the tab is visible and the
  // figure on screen, measured from the frames actually drawn, so a tab opened in the background starts at the
  // projection rather than jumping to its end. Reduced motion: no autoplay; Play still plays once on request.
  const MOVE = 3200, HOLD0 = 1200, HOLD1 = 2800;
  let looping = false, playing = false, clock = 0, last = null, visible = true;
  function stop() { cancelAnimationFrame(raf); playing = false; looping = false; last = null; playBtn.textContent = '▶'; playBtn.setAttribute('aria-label', 'Play from projection to figure'); }
  function tick(now) {
    if (!playing) return;
    if (document.hidden || !visible) { last = null; raf = requestAnimationFrame(tick); return; }
    if (last !== null) clock += Math.min(now - last, 100);  // never jump more than a frame's worth
    last = now;
    const cycle = HOLD0 + MOVE + HOLD1;
    if (!looping && clock >= HOLD0 + MOVE) { slider.value = 1000; draw(1); stop(); return; }
    const c = clock % cycle;
    const t = c < HOLD0 ? 0 : Math.min(1, (c - HOLD0) / MOVE);
    slider.value = Math.round(t * 1000); draw(t);
    raf = requestAnimationFrame(tick);
  }
  function play(loop) {
    cancelAnimationFrame(raf);
    const t = slider.value / 1000;
    clock = t >= 1 ? 0 : HOLD0 + t * MOVE;
    looping = !!loop; playing = true; last = null;
    playBtn.textContent = '❚❚'; playBtn.setAttribute('aria-label', 'Pause');
    raf = requestAnimationFrame(tick);
  }
  const morphChips = $('morph-chips');
  morphs.forEach(m => {
    const c = el('button', { className: 'chip', role: 'tab' }, [m.title, el('small', { textContent: m.id })]);
    c.dataset.id = m.id;
    c.onclick = () => { stop(); slider.value = 0; setMorph(m); if (!reduce) play(true); };
    morphChips.append(c);
  });
  slider.oninput = () => { stop(); draw(slider.value / 1000); };
  playBtn.onclick = () => { if (playing) { stop(); return; } play(!reduce); };
  if (morphs.length) {
    setMorph(morphs[0]);
    slider.value = 0; draw(0);
    new IntersectionObserver(es => { visible = es.some(e => e.isIntersecting); }, { threshold: 0.3 }).observe($('morph'));
    if (!reduce) play(true);
  } else $('morph').hidden = true;
})();
