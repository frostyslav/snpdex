'use strict';

(() => {
  const $ = (id) => document.getElementById(id);
  const fmt = new Intl.NumberFormat();

  // h builds an element. Text is always set as text, never parsed as HTML.
  function h(tag, attrs, ...children) {
    const node = document.createElement(tag);
    for (const [key, value] of Object.entries(attrs || {})) {
      if (value == null || value === false) continue;
      if (key === 'class') node.className = value;
      else if (key === 'text') node.textContent = value;
      else if (key === 'on') for (const [ev, fn] of Object.entries(value)) node.addEventListener(ev, fn);
      else if (key === 'css') for (const [prop, v] of Object.entries(value)) node.style.setProperty(prop, v);
      else node.setAttribute(key, value === true ? '' : value);
    }
    for (const child of children.flat(Infinity)) {
      if (child != null && child !== false) node.append(child);
    }
    return node;
  }

  async function request(path, options) {
    const res = await fetch(path, options);
    const json = (res.headers.get('content-type') || '').includes('json') ? await res.json() : null;
    if (!res.ok) {
      const err = new Error((json && json.error) || res.statusText || 'Request failed');
      err.body = json;
      throw err;
    }
    return json;
  }

  let toastTimer = 0;
  function toast(message) {
    const t = $('toast');
    t.textContent = message;
    t.hidden = false;
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => { t.hidden = true; }, 4500);
  }

  const pref = {
    get(key, fallback) {
      try { const v = localStorage.getItem('snpdex.' + key); return v == null ? fallback : JSON.parse(v); } catch (_) { return fallback; }
    },
    set(key, value) { try { localStorage.setItem('snpdex.' + key, JSON.stringify(value)); } catch (_) { /* private mode */ } },
  };

  // ---------------------------------------------------------------- state --

  const CLASS_INFO = {
    pathogenic: 'Variants ClinVar submitters classify as causing disease.',
    likely_pathogenic: 'Probably disease-causing, with less evidence.',
    conflicting: 'Submitters disagree; at least one says pathogenic.',
    risk: 'Raises risk, or has low penetrance.',
    drug_response: 'Changes how a drug works.',
    protective: 'Lowers risk.',
    other: 'Other classifications.',
  };

  const COLUMNS = [
    { id: 'finding', label: 'Finding', fixed: true },
    { id: 'gene', label: 'Gene' },
    { id: 'rsid', label: 'rsID' },
    { id: 'genotype', label: 'Your genotype' },
    { id: 'what', label: 'Condition or drug', fixed: true },
    { id: 'evidence', label: 'Evidence' },
    { id: 'toggle', label: '', fixed: true },
  ];

  const blankFilters = () => ({ q: '', source: '', classes: new Set(), levels: new Set(), stars: '0', zygosity: '', hideRare: false, chromosome: '', category: '' });

  const state = {
    status: null,
    facets: { classes: [], levels: [], chromosomes: [], categories: [] },
    filters: blankFilters(),
    sort: 'importance',
    page: 1,
    pageSize: pref.get('pageSize', 50),
    pages: 1,
    filtered: 0,
    rows: [],
    current: -1,
    open: new Set(),
    hidden: new Set(pref.get('hiddenColumns', [])),
    ollama: { available: false, models: [], url: '' },
    chat: [],
    lastImport: null,
    seq: 0,
    poll: 0,
  };

  const visibleColumns = () => COLUMNS.filter((c) => c.fixed || !state.hidden.has(c.id));

  function query(extra) {
    const f = state.filters;
    const p = new URLSearchParams();
    if (f.q.trim()) p.set('q', f.q.trim());
    if (f.source) p.set('source', f.source);
    for (const c of f.classes) p.append('class', c);
    for (const l of f.levels) p.append('level', l);
    if (f.stars !== '0') p.set('min_stars', f.stars);
    if (f.zygosity) p.set('zygosity', f.zygosity);
    if (f.hideRare) p.set('hide_rare', '1');
    if (f.chromosome) p.set('chromosome', f.chromosome);
    if (f.category) p.set('category', f.category);
    p.set('sort', state.sort);
    for (const [k, v] of Object.entries(extra || {})) p.set(k, v);
    return p;
  }

  // -------------------------------------------------------------- loading --

  async function loadStatus() {
    state.status = await request('/api/status');
    renderBar();
    renderLayout();
  }

  async function loadFacets() {
    state.facets = await request('/api/facets');
    renderFilters();
  }

  async function loadRows() {
    const seq = ++state.seq;
    let data;
    try {
      data = await request('/api/findings?' + query({ page: state.page, page_size: state.pageSize }));
    } catch (e) {
      toast(e.message);
      return;
    }
    if (seq !== state.seq) return; // superseded by a newer request
    if (state.page > data.pages) {
      state.page = data.pages;
      loadRows();
      return;
    }
    state.rows = data.findings;
    state.filtered = data.filtered;
    state.pages = data.pages;
    state.current = state.rows.length ? Math.min(Math.max(state.current, 0), state.rows.length - 1) : -1;
    renderTable();
    renderPager();
  }

  async function refresh() {
    await Promise.all([loadStatus(), loadFacets()]);
    if (hasResults()) await loadRows();
  }

  const hasResults = () => state.status && state.status.genome.loaded && state.status.sources.length > 0;

  // ------------------------------------------------------------ top bar ---

  function renderBar() {
    const g = state.status.genome;
    $('genome-line').textContent = g.loaded
      ? [g.source || 'Genome', g.format, g.build, fmt.format(g.snps) + ' SNPs'].filter(Boolean).join(' \u00b7 ')
      : 'No genome imported';
  }

  function renderLayout() {
    const ready = hasResults();
    $('side').hidden = !ready;
    $('results').hidden = !ready;
    $('setup').hidden = ready;
    if (ready) {
      renderSummary();
      renderNotices();
    } else {
      renderSetup();
    }
  }

  // ---------------------------------------------------------- first run ---

  function dropZone() {
    const input = h('input', { type: 'file', accept: '.txt,.csv,.tsv,.zip,.gz', 'aria-label': 'Raw DNA file' });
    const zone = h('label', { class: 'drop' }, h('span', { text: 'Drop your raw DNA file here, or click to choose it' }), input);
    input.addEventListener('change', () => input.files[0] && uploadGenome(input.files[0]));
    zone.addEventListener('dragover', (e) => { e.preventDefault(); zone.classList.add('over'); });
    zone.addEventListener('dragleave', () => zone.classList.remove('over'));
    zone.addEventListener('drop', (e) => {
      e.preventDefault();
      zone.classList.remove('over');
      if (e.dataTransfer.files[0]) uploadGenome(e.dataTransfer.files[0]);
    });
    return zone;
  }

  function renderSetup() {
    const s = state.status;
    const g = s.genome;
    const haveData = s.sources.length > 0;
    $('setup').replaceChildren(
      h('h1', { text: 'Explore your DNA data' }),
      h('p', { text: 'snpdex compares the raw data file from a consumer DNA test with ClinVar, the public archive of clinically relevant variants, ClinPGx, which describes how genotypes affect drug response, and the GWAS Catalog, which lists variants linked to traits in large studies. Everything runs on this computer.' }),
      h('div', { class: 'steps' },
        h('div', { class: 'step' + (g.loaded ? ' done' : '') },
          h('h2', { text: g.loaded ? 'Genome imported' : 'Import your raw data' }),
          g.loaded
            ? h('p', { text: `${fmt.format(g.snps)} SNPs from ${g.source || 'your file'}. You can replace it in Data.` })
            : [h('p', { text: '23andMe, AncestryDNA, MyHeritage and FamilyTreeDNA files work, including the .zip as downloaded.' }), dropZone()],
          importReport()),
        h('div', { class: 'step' + (haveData ? ' done' : '') },
          h('h2', { text: haveData ? 'Reference data downloaded' : 'Download the reference data' }),
          h('p', { text: 'Choose the catalogues to download; it takes a few minutes. Your genome is not sent anywhere.' }),
          updatePanel())));
  }

  function importReport() {
    const li = state.lastImport;
    if (!li) return null;
    if (!li.ok) return h('div', { class: 'notice bad' }, h('p', { text: 'Import failed: ' + li.error }));
    const r = li.report;
    const lines = [
      r.no_calls && `${fmt.format(r.no_calls)} positions were not called by the chip`,
      r.duplicates && `${fmt.format(r.duplicates)} duplicate rows ignored`,
      r.malformed && `${fmt.format(r.malformed)} unreadable rows skipped`,
      r.invalid_alleles && `${fmt.format(r.invalid_alleles)} unrecognized alleles treated as no-calls`,
      ...(r.warnings || []),
    ].filter(Boolean);
    return h('div', { class: 'notice' },
      h('div', {}, h('p', { text: `Imported ${fmt.format(r.imported)} SNPs (${r.format}${r.build ? ', ' + r.build : ''}).` }),
        lines.length ? h('ul', { class: 'report' }, lines.map((l) => h('li', { text: l }))) : null));
  }

  async function uploadGenome(file) {
    toast('Reading ' + file.name + '\u2026');
    const body = new FormData();
    body.append('file', file, file.name);
    try {
      const res = await request('/api/import', { method: 'POST', body });
      state.lastImport = { ok: true, report: res.report };
      toast(`Imported ${fmt.format(res.report.imported)} SNPs`);
      state.open.clear();
      await refresh();
    } catch (e) {
      state.lastImport = { ok: false, error: e.message };
      toast('Import failed');
      renderLayout();
    }
    if ($('data-dialog').open) renderData();
  }

  // ------------------------------------------------------- update panel ---

  function updatePanel() {
    const u = state.status.update;
    const running = u.state === 'running';
    const parts = [];
    if (running) {
      const pct = u.total > 0 ? Math.round((u.bytes / u.total) * 100) : 0;
      const what = u.step === 'downloading'
        ? `Downloading ${label(u.source)}` + (u.total > 0 ? `: ${pct}% of ${(u.total / 1e6).toFixed(0)} MB` : '')
        : u.step === 'importing' ? `Importing ${label(u.source)}` + (u.records ? `: ${fmt.format(u.records)} records` : '') : 'Starting';
      parts.push(h('div', { class: 'meter' + (u.step === 'downloading' && u.total > 0 ? '' : ' busy') },
        h('span', { css: { '--w': pct + '%' } })), h('p', { class: 'muted', text: what + '\u2026' }));
    } else if (u.state === 'failed') {
      parts.push(h('div', { class: 'notice bad' }, h('p', { text: 'The update failed: ' + u.message })));
    } else if (u.state === 'cancelled') {
      parts.push(h('div', { class: 'notice warn' }, h('p', { text: 'The update was stopped. The data stored before it is unchanged.' })));
    }
    const chosen = selectedCatalogs();
    const mb = chosen.reduce((sum, c) => sum + c.size_mb, 0);
    parts.unshift(catalogPicker(running));
    parts.push(running
      ? h('button', { class: 'btn', type: 'button', text: 'Stop', on: { click: stopUpdate } })
      : h('button', {
        class: 'btn primary', type: 'button', text: state.status.sources.length ? 'Update selected' : 'Download selected',
        disabled: chosen.length === 0, on: { click: startUpdate },
      }));
    if (!running) parts.push(h('p', { class: 'catalogs-total', text: chosen.length ? `${chosen.length} selected, about ${fmt.format(mb)} MB.` : 'Select at least one catalogue.' }));
    return h('div', {}, parts);
  }

  const catalogs = () => state.status.catalogs || [];
  const selectedCatalogs = () => catalogs().filter((c) => c.selected);
  const label = (source) => (catalogs().find((c) => c.id === source) || { name: source }).name;
  const shortDate = (iso) => (iso ? new Date(iso).toLocaleDateString() : '');

  // catalogPicker lists every catalogue with a checkbox. The choice is saved at
  // once and decides what "Update" downloads, here and in "snpdex update".
  function catalogPicker(locked) {
    const list = catalogs();
    const byId = Object.fromEntries(list.map((c) => [c.id, c]));
    return h('div', { class: 'catalogs', role: 'group', 'aria-label': 'Catalogues to download' }, list.map((c) => {
      const box = h('input', { type: 'checkbox', disabled: locked });
      box.checked = c.selected;
      box.addEventListener('change', () => saveSelection(c, box.checked, byId));
      const meta = [c.license, `about ${fmt.format(c.size_mb)} MB`,
        c.downloaded ? `downloaded ${shortDate(c.downloaded.updated_at)}${c.selected ? '' : ', not updated'}` : 'not downloaded'];
      return h('label', { class: 'catalog' + (locked ? ' locked' : '') },
        box,
        h('span', { class: 'name' }, c.name,
          (c.requires || []).length ? h('small', { class: 'muted', text: 'adds to ' + c.requires.map((r) => (byId[r] || { name: r }).name).join(', ') }) : null),
        h('p', { class: 'about', text: c.description }),
        h('p', { class: 'meta' }, meta.join(' \u00b7 ')));
    }));
  }

  // saveSelection applies a click. A catalogue that adds detail to another one
  // selects it too, and unselecting a catalogue unselects its add-ons, unless
  // the data they need is already downloaded.
  async function saveSelection(c, on, byId) {
    const chosen = new Set(selectedCatalogs().map((x) => x.id));
    const covered = (id) => chosen.has(id) || (byId[id] && byId[id].downloaded);
    if (on) {
      const add = (x) => { chosen.add(x.id); for (const r of x.requires || []) if (!covered(r)) add(byId[r]); };
      add(c);
    } else {
      chosen.delete(c.id);
      for (let again = true; again;) {
        again = false;
        for (const x of catalogs()) {
          if (chosen.has(x.id) && (x.requires || []).some((r) => !covered(r))) { chosen.delete(x.id); again = true; }
        }
      }
    }
    try {
      const res = await request('/api/catalogs', {
        method: 'PUT', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ selected: [...chosen] }),
      });
      state.status.catalogs = res.catalogs;
    } catch (e) {
      toast(e.message);
    }
    renderPanels();
  }
  function renderPanels() {
    if (!hasResults()) renderSetup();
    if ($('data-dialog').open) renderData();
  }

  async function startUpdate() {
    try {
      await request('/api/update', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: '{}' });
    } catch (e) {
      toast(e.message);
    }
    await loadStatus();
    if ($('data-dialog').open) renderData();
    watchUpdate();
  }

  async function stopUpdate() {
    try { await request('/api/update', { method: 'DELETE' }); } catch (e) { toast(e.message); }
  }

  function watchUpdate() {
    clearInterval(state.poll);
    state.poll = setInterval(async () => {
      try { await loadStatus(); } catch (_) { return; }
      if ($('data-dialog').open) renderData();
      if (state.status.update.state !== 'running') {
        clearInterval(state.poll);
        if (state.status.update.state === 'done') toast('Reference data updated');
        await loadFacets();
        if (hasResults()) await loadRows();
      }
    }, 1000);
  }

  // ------------------------------------------------------------- summary ---

  function count(list, name) {
    const item = list.find((x) => x.name === name);
    return item ? item.count : 0;
  }

  function renderSummary() {
    const st = state.status.stats;
    const attention = count(st.classes, 'pathogenic') + count(st.classes, 'likely_pathogenic');
    const strongPgx = ['1A', '1B', '2A', '2B'].reduce((n, l) => n + count(st.levels, l), 0);
    const tiles = [
      { n: attention, text: 'pathogenic or likely pathogenic', c: 'var(--c-pathogenic)', apply: (f) => { f.source = 'clinvar'; f.classes = new Set(['pathogenic', 'likely_pathogenic']); } },
      { n: count(st.classes, 'risk') + count(st.classes, 'protective'), text: 'risk factors and protective variants', c: 'var(--c-risk)', apply: (f) => { f.source = 'clinvar'; f.classes = new Set(['risk', 'protective']); } },
      { n: strongPgx, text: 'medicine findings with strong evidence (level 1-2)', c: 'var(--c-pgx)', apply: (f) => { f.source = 'clinpgx'; f.levels = new Set(['1A', '1B', '2A', '2B']); } },
      { n: count(st.classes, 'conflicting'), text: 'conflicting classifications', c: 'var(--c-conflicting)', apply: (f) => { f.source = 'clinvar'; f.classes = new Set(['conflicting']); } },
      { n: st.gwas, text: 'trait associations from the GWAS Catalog', c: 'var(--c-gwas)', apply: (f) => { f.source = 'gwas'; } },
      ...st.snpedia > 0 ? [{ n: st.snpedia, text: 'genotype ratings from SNPedia', c: 'var(--c-snpedia)', apply: (f) => { f.source = 'snpedia'; } }] : [],
      { n: st.findings, text: 'findings in total', c: 'var(--line)', apply: () => {} },
    ];
    $('tab-snpedia').hidden = !(st.snpedia > 0 || state.filters.source === 'snpedia');
    $('summary').replaceChildren(...tiles.map((t) => h('button', {
      class: 'tile', type: 'button', css: { '--c': t.c }, title: 'Show these findings',
      on: { click: () => { state.filters = blankFilters(); t.apply(state.filters); syncFilterInputs(); changed(); } },
    }, h('b', { text: fmt.format(t.n) }), h('span', { text: t.text }))));
  }

  function renderNotices() {
    const st = state.status.stats;
    const notes = [];
    if (count(st.classes, 'pathogenic') + count(st.classes, 'likely_pathogenic') > 0) {
      notes.push(h('div', { class: 'notice warn' }, h('div', {},
        h('p', { text: 'A pathogenic result from a consumer chip is not a diagnosis. Chips often miscall rare variants: in a UK Biobank study, most very rare pathogenic variants found by chips were not confirmed by sequencing.' }),
        h('p', {}, 'Confirm any result that matters with a clinical test, and talk to a doctor or genetic counselor. ',
          h('a', { href: 'https://doi.org/10.1136/bmj.n214', target: '_blank', rel: 'noopener noreferrer', text: 'Weedon et al., BMJ 2021' }), '.'))));
    }
    const chk = st.check;
    if (chk.checked >= 200 && chk.mismatches / chk.checked > 0.02) {
      notes.push(h('div', { class: 'notice bad' }, h('p', {
        text: `${fmt.format(chk.mismatches)} of ${fmt.format(chk.checked)} ClinVar positions in your file have a base ClinVar does not list there. That is more than expected; the file may use another strand or genome build, so treat the results with caution.`,
      })));
    }
    if (chk.gwas_unclear > 0 && state.filters.source === 'gwas') {
      notes.push(h('div', { class: 'notice' }, h('p', {
        text: `${fmt.format(chk.gwas_unclear)} associations are left out because your genotype cannot tell which DNA strand the study used. ${fmt.format(chk.gwas_converted)} risk alleles reported on the minus strand were converted and are marked.`,
      })));
    }
    $('notices').replaceChildren(...notes);
  }

  // ------------------------------------------------------------- filters ---

  function renderFilters() {
    const f = state.filters;
    const checkList = (items, selected, color) => items.map((item) => {
      const box = h('input', { type: 'checkbox' });
      box.checked = selected.has(item.name);
      box.addEventListener('change', () => {
        if (box.checked) selected.add(item.name); else selected.delete(item.name);
        changed();
      });
      return h('label', { class: 'check' + (item.count ? '' : ' zero'), title: CLASS_INFO[item.name] || null },
        box, color ? h('span', { class: 'dot', css: { '--c': color(item.name) } }) : null,
        h('span', { text: item.label }), h('span', { class: 'n', text: fmt.format(item.count) }));
    });
    $('class-list').replaceChildren(...checkList(state.facets.classes, f.classes, (n) => `var(--c-${n})`));
    $('level-list').replaceChildren(...checkList(state.facets.levels, f.levels, null));
    const chrom = $('f-chromosome');
    chrom.replaceChildren(h('option', { value: '', text: 'all' }), ...state.facets.chromosomes.map((c) => h('option', { value: c, text: c })));
    chrom.value = f.chromosome;
    const cats = state.facets.categories || [];
    $('category-field').hidden = cats.length === 0;
    const cat = $('f-category');
    cat.replaceChildren(h('option', { value: '', text: 'all' }), ...cats.map((c) => h('option', { value: c.name, text: `${c.label} (${fmt.format(c.count)})` })));
    cat.value = f.category;
  }

  function syncFilterInputs() {
    const f = state.filters;
    $('q').value = f.q;
    $('f-stars').value = f.stars;
    $('f-zygosity').value = f.zygosity;
    $('f-hide-rare').checked = f.hideRare;
    $('f-chromosome').value = f.chromosome;
    $('f-category').value = f.category;
    for (const tab of document.querySelectorAll('.tab')) tab.setAttribute('aria-selected', String(tab.dataset.source === f.source));
    renderFilters();
  }

  function changed() {
    if (hasResults()) renderNotices();
    state.page = 1;
    state.current = 0;
    state.open.clear();
    loadRows();
  }

  function resetFilters() {
    state.filters = blankFilters();
    syncFilterInputs();
    changed();
  }

  function setSource(source) {
    state.filters.source = source;
    syncFilterInputs();
    changed();
  }

  // --------------------------------------------------------------- table ---

  function stars(n) {
    return h('span', { class: 'stars', title: `${n} of 4 review stars`, 'aria-label': `${n} of 4 review stars` },
      '\u2605'.repeat(n), h('span', { class: 'off', text: '\u2605'.repeat(4 - n) }));
  }

  function colorOf(f) {
    if (f.source === 'gwas') return 'var(--c-gwas)';
    if (f.source === 'snpedia') return 'var(--c-snpedia)';
    return f.source === 'clinpgx' ? 'var(--c-pgx)' : `var(--c-${f.class})`;
  }

  function cell(col, f) {
    switch (col.id) {
      case 'finding':
        return h('td', {}, h('span', { class: 'label', css: { '--c': colorOf(f) }, text: f.source === 'clinpgx' ? 'Drug response' : f.label }),
          h('span', { class: 'src', text: label(f.source) }));
      case 'gene':
        return h('td', {}, h('span', { class: 'gene', text: f.gene || '\u2014' }));
      case 'rsid':
        return h('td', {}, h('span', { class: 'rsid', text: f.rsid }));
      case 'genotype':
        return h('td', {}, h('span', { class: 'gt', text: f.genotype }),
          f.zygosity ? h('span', { class: 'gt-note', text: f.copies === 1 ? 'one copy' : 'two copies' }) : null);
      case 'what': {
        if (f.source === 'clinpgx') {
          return h('td', { class: 'what' }, h('span', { text: f.drugs.join(', ') }), h('span', { class: 'sub', text: f.summary }));
        }
        if (f.source === 'gwas') {
          return h('td', { class: 'what' }, h('span', { text: f.summary }),
            h('span', { class: 'sub' }, `risk allele ${f.risk_allele}, ${f.studies} ${f.studies === 1 ? 'study' : 'studies'}`,
              f.strand === 'converted' ? [' ', h('span', { class: 'tag', title: `Reported as ${f.reported_allele} on the minus strand`, text: 'strand converted' })] : null));
        }
        if (f.source === 'snpedia') {
          return h('td', { class: 'what' }, h('span', { text: f.summary }),
            h('span', { class: 'sub' }, f.repute || 'Not rated good or bad',
              f.strand === 'converted' ? [' ', h('span', { class: 'tag', title: `SNPedia writes ${f.reported_genotype} on the minus strand`, text: 'strand converted' })] : null));
        }
        const conds = f.conditions || [];
        return h('td', { class: 'what' }, h('span', { text: conds[0] || 'No condition named' }),
          conds.length > 1 ? h('span', { class: 'sub', text: `and ${conds.length - 1} more` }) : null,
          f.rare ? h('span', { class: 'sub' }, h('span', { class: 'tag', text: 'rare variant' })) : null);
      }
      case 'evidence':
        if (f.source === 'gwas') return h('td', {}, h('span', { class: 'level gwas', title: 'p-value of the strongest study', text: 'p ' + f.p_value }));
        if (f.source === 'snpedia') return h('td', {}, h('span', { class: 'level snpedia', title: 'SNPedia magnitude, from 0 to about 10', text: 'mag ' + f.magnitude }));
        return h('td', {}, f.source === 'clinpgx' ? h('span', { class: 'level', title: 'ClinPGx level of evidence, 1A strongest', text: f.level }) : stars(f.stars));
      case 'toggle':
        return h('td', { 'aria-hidden': 'true' }, h('span', { class: 'chev', text: '\u203a' }));
    }
    return h('td');
  }

  function renderHead() {
    $('head-row').replaceChildren(...visibleColumns().map((c) => h('th', { scope: 'col', text: c.label })));
  }

  function renderTable() {
    renderHead();
    const cols = visibleColumns();
    const out = [];
    state.rows.forEach((f, i) => {
      const open = state.open.has(f.id);
      const tr = h('tr', {
        class: 'item' + (i === state.current ? ' current' : ''), tabindex: '0', 'aria-expanded': String(open), 'data-i': String(i),
        on: { click: (e) => { if (!e.target.closest('a, button, select, textarea')) toggle(i); } },
      }, cols.map((c) => cell(c, f)));
      out.push(tr);
      if (open) out.push(h('tr', { class: 'details' }, h('td', { colspan: String(cols.length) }, details(f))));
    });
    $('rows').replaceChildren(...out);
    const empty = $('empty');
    empty.hidden = state.rows.length > 0;
    empty.textContent = state.status.stats.findings
      ? 'No findings match these filters.'
      : 'No findings. None of the variants in your file appear in the reference data with a classification snpdex shows.';
  }

  function toggle(i) {
    const f = state.rows[i];
    if (!f) return;
    if (state.open.has(f.id)) state.open.delete(f.id); else state.open.add(f.id);
    state.current = i;
    renderTable();
    focusCurrent();
  }

  function focusCurrent() {
    const row = $('rows').querySelector(`tr.item[data-i="${state.current}"]`);
    if (row) { row.focus({ preventScroll: true }); row.scrollIntoView({ block: 'nearest' }); }
  }

  function move(delta) {
    const i = state.current + delta;
    if (i < 0 || i >= state.rows.length) return;
    state.current = i;
    for (const row of $('rows').querySelectorAll('tr.item')) row.classList.toggle('current', row.dataset.i === String(i));
    focusCurrent();
  }

  // ------------------------------------------------------------- details ---

  function details(f) {
    const facts = f.source === 'clinpgx' ? pgxFacts(f) : f.source === 'gwas' ? gwasFacts(f) : f.source === 'snpedia' ? snpediaFacts(f) : clinvarFacts(f);
    return h('div', { class: 'detail' }, h('div', {}, facts), aiBox(f));
  }

  function clinvarFacts(f) {
    const copies = f.copies === 1 ? 'one copy' : 'two copies';
    const items = [
      ['Classification', f.significance],
      ['Review', h('span', {}, stars(f.stars), ' ', f.review_status || 'not stated')],
      ['Your genotype', `${f.genotype}: ${copies} of the ${f.alt} allele (reference ${f.ref}), ${f.zygosity}`],
      ['Position', `chromosome ${f.chromosome}, ${fmt.format(f.position)} (GRCh37)`],
      ['Population frequency', f.allele_freq != null ? `${(f.allele_freq * 100).toPrecision(2)}% of alleles` : 'not reported'],
      ...(f.inheritance || []).length ? [['Inheritance', f.inheritance.join(', ')]] : [],
    ];
    const notes = [];
    if (f.rare && (f.class === 'pathogenic' || f.class === 'likely_pathogenic' || f.class === 'conflicting')) {
      notes.push(h('div', { class: 'notice warn' }, h('p', { text: 'This is a rare variant. Chip calls of rare variants are often wrong, so confirm it with a clinical test before drawing conclusions.' })));
    }
    const mode = (f.inheritance || []).join(' and ').toLowerCase();
    if (f.implication === 'carrier') {
      notes.push(h('div', { class: 'notice' }, h('p', { text: `This condition is inherited as ${mode}. With one copy of the variant you are most likely a carrier, not affected, but you can pass it on. Chip results can be wrong, so confirm with a clinical test.` })));
    } else if (f.implication === 'may_be_affected') {
      notes.push(h('div', { class: 'notice warn' }, h('p', { text: `This condition is inherited as ${mode}. With ${f.copies === 1 ? 'one copy' : 'two copies'} of the variant you may be affected. Confirm with a clinical test and talk to a doctor or genetic counselor.` })));
    } else if (f.copies === 1 && (f.class === 'pathogenic' || f.class === 'likely_pathogenic')) {
      notes.push(h('div', { class: 'notice' }, h('p', { text: mode
        ? `The condition is inherited as ${mode}, so one copy does not settle whether you are affected. Check the condition.`
        : 'With one copy, a variant linked to a recessive condition usually makes you a carrier rather than affected. snpdex does not know the inheritance pattern of this condition (download the MedGen catalogue, and ClinVar again, to add it); check the condition.' })));
    }
    return [
      h('h3', { text: 'ClinVar' }),
      h('dl', {}, items.map(([k, v]) => [h('dt', { text: k }), h('dd', {}, v)])),
      h('h3', { text: 'Conditions' }),
      (f.conditions || []).length ? h('ul', {}, f.conditions.map((c) => h('li', { text: c }))) : h('p', { class: 'muted', text: 'None named.' }),
      (f.validity || []).length ? [h('h3', { text: 'ClinGen gene-disease validity' }),
        h('ul', {}, f.validity.map((v) => h('li', {}, `${v.gene} and ${v.disease}: `, h('strong', { text: v.classification }),
          v.moi ? `, ${v.moi.toLowerCase()}` : '', ' ', v.url ? h('a', { href: v.url, target: '_blank', rel: 'noopener noreferrer', text: 'curation' }) : null))),
        h('p', { class: 'muted', text: 'Definitive, strong and moderate mean the gene is known to cause the disease. Limited, disputed and refuted mean the evidence is weak or against it.' })] : null,
      notes,
      h('div', { class: 'links' }, h('a', { class: 'btn small', href: f.url, target: '_blank', rel: 'noopener noreferrer', text: 'Open in ClinVar' })),
    ];
  }

  function gwasFacts(f) {
    const copies = f.copies === 1 ? 'one copy' : 'two copies';
    const items = [
      ['Trait', f.summary],
      ['Your genotype', `${f.genotype}: ${copies} of the ${f.risk_allele} allele, ${f.zygosity}`],
      ['Risk allele', f.strand === 'converted'
        ? `${f.risk_allele}, converted: the study reported ${f.reported_allele}, the same allele read on the opposite (minus) strand`
        : `${f.risk_allele}, as reported`],
      ['Strongest p-value', f.p_value],
      ['Effect size', f.effect || 'not reported'],
      ['Risk allele frequency', f.risk_allele_freq != null ? `${(f.risk_allele_freq * 100).toPrecision(2)}% in the study` : 'not reported'],
      ...(f.trait_categories || []).length ? [['Category', f.trait_categories.join(', ')]] : [],
      ['Studies', fmt.format(f.studies)],
      ['Position', `chromosome ${f.chromosome}, ${fmt.format(f.position)} (your file's build)`],
    ];
    return [
      h('h3', { text: 'GWAS Catalog association' }),
      h('dl', {}, items.map(([k, v]) => [h('dt', { text: k }), h('dd', {}, v)])),
      h('h3', { text: 'Strongest study' }),
      h('p', { text: f.study_title || 'not stated' }),
      h('p', { class: 'muted', text: f.citation }),
      h('div', { class: 'notice' }, h('p', { text: 'A genome-wide association is a statistical link found across many people. It does not mean the variant causes the trait, and each variant usually changes the odds only a little. The catalog reports the risk allele as the study did; if your chip reports the other strand, the result can be wrong.' })),
      h('div', { class: 'links' },
        h('a', { class: 'btn small', href: f.url, target: '_blank', rel: 'noopener noreferrer', text: 'Open in the GWAS Catalog' }),
        f.pubmed_id ? h('a', { class: 'btn small', href: 'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(f.pubmed_id) + '/', target: '_blank', rel: 'noopener noreferrer', text: 'Open the study in PubMed' }) : null),
    ];
  }
  function snpediaFacts(f) {
    const basis = { clinvar: "the alleles ClinVar lists at this variant", orientation: "SNPedia's orientation field for this variant", assumed: 'an assumption: SNPedia gives no strand for this variant' }[f.strand_basis] || '';
    const items = [
      ['Rating', f.repute ? `${f.repute}, magnitude ${f.magnitude}` : `magnitude ${f.magnitude}`],
      ['Your genotype', `${f.genotype}, ${f.zygosity}`],
      ['Strand', f.strand === 'converted'
        ? `converted: SNPedia writes this genotype as ${f.reported_genotype}, which is the opposite (minus) strand. Decided from ${basis}.`
        : `as written. Decided from ${basis}.`],
      ['Position', `chromosome ${f.chromosome}, ${fmt.format(f.position)} (your file's build)`],
    ];
    return [
      h('h3', { text: 'SNPedia genotype rating' }),
      h('dl', {}, items.map(([k, v]) => [h('dt', { text: k }), h('dd', {}, v)])),
      h('h3', { text: 'Summary' }),
      h('p', { text: f.summary }),
      h('div', { class: 'notice' }, h('p', { text: 'SNPedia is a wiki written by volunteers. Magnitude says how much SNPedia editors think the genotype matters; it is not a clinical classification and can be out of date. At A/T and C/G variants the strand cannot be checked against the alleles, so the rating may belong to the opposite genotype.' })),
      h('div', { class: 'notice' }, h('p', {}, 'SNPedia content is licensed ',
        h('a', { href: 'https://creativecommons.org/licenses/by-nc-sa/3.0/', target: '_blank', rel: 'noopener noreferrer', text: 'CC BY-NC-SA 3.0' }),
        ': give credit to SNPedia, do not use it commercially, and share anything you build from it under the same licence.')),
      h('div', { class: 'links' }, h('a', { class: 'btn small', href: f.url, target: '_blank', rel: 'noopener noreferrer', text: 'Open on SNPedia' })),
    ];
  }
  function pgxFacts(f) {
    return [
      h('h3', { text: 'ClinPGx clinical annotation' }),
      h('dl', {},
        h('dt', { text: 'Drugs' }), h('dd', { text: f.drugs.join(', ') || 'not stated' }),
        h('dt', { text: 'Category' }), h('dd', { text: (f.categories || []).join(', ') || 'not stated' }),
        h('dt', { text: 'Evidence' }), h('dd', {}, h('span', { class: 'level', text: f.level }), ' on a scale from 1A (strongest) to 4'),
        h('dt', { text: 'Your genotype' }), h('dd', { text: f.genotype }),
        (f.phenotypes || []).length ? [h('dt', { text: 'Studied in' }), h('dd', { text: f.phenotypes.join(', ') })] : null),
      h('h3', { text: 'For your genotype' }),
      h('p', { text: f.summary }),
      (f.others || []).length ? [h('h3', { text: 'Other genotypes' }),
        h('table', { class: 'others' }, h('tbody', {}, f.others.map((o) => h('tr', {}, h('td', {}, h('span', { class: 'gt', text: o.genotype })), h('td', { text: o.text })))))] : null,
      h('div', { class: 'notice' }, h('p', { text: 'Do not change a medicine because of this result. Bring it to your doctor or pharmacist.' })),
      h('div', { class: 'links' }, h('a', { class: 'btn small', href: f.url, target: '_blank', rel: 'noopener noreferrer', text: 'Open in ClinPGx' })),
    ];
  }

  function modelSelect() {
    const sel = h('select', { 'aria-label': 'Model' });
    fillModels(sel);
    return sel;
  }

  function fillModels(sel) {
    const saved = pref.get('model', '');
    const models = state.ollama.models;
    sel.replaceChildren(...(models.length ? models.map((m) => h('option', { value: m, text: m })) : [h('option', { value: '', text: 'no models found' })]));
    if (models.includes(saved)) sel.value = saved;
    sel.onchange = () => pref.set('model', sel.value);
  }

  function aiBox(f) {
    const out = h('div', { class: 'ai-out', hidden: true });
    const sel = modelSelect();
    const btn = h('button', { class: 'btn small primary', type: 'button', text: 'Explain', disabled: !state.ollama.available });
    btn.addEventListener('click', async () => {
      if (!sel.value) { toast('Choose a model first'); return; }
      out.hidden = false;
      out.textContent = '';
      btn.disabled = true;
      try {
        await stream('/api/ollama/explain', { id: f.id, model: sel.value }, (t) => { out.textContent += t; });
      } catch (e) {
        out.textContent += (out.textContent ? '\n\n' : '') + 'Error: ' + e.message;
      } finally {
        btn.disabled = false;
      }
    });
    return h('div', { class: 'ai' },
      h('h3', { text: 'Explain with local AI' }),
      h('p', { class: 'muted', text: state.ollama.available ? `Sends this finding, not your genome, to Ollama at ${state.ollama.url}.` : `Ollama is not reachable at ${state.ollama.url || 'the configured address'}.` }),
      h('div', { class: 'ai-row' }, sel, btn), out);
  }

  // Reads a server-sent event stream of {token}, {error} and {done}.
  async function stream(url, body, onToken) {
    const res = await fetch(url, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
    if (!res.ok) {
      let message = res.statusText;
      try { message = (await res.json()).error || message; } catch (_) { /* keep status text */ }
      throw new Error(message);
    }
    const reader = res.body.getReader();
    const decoder = new TextDecoder();
    let buffer = '';
    for (;;) {
      const { value, done } = await reader.read();
      if (done) return;
      buffer += decoder.decode(value, { stream: true });
      let end;
      while ((end = buffer.indexOf('\n\n')) >= 0) {
        const line = buffer.slice(0, end).split('\n').find((l) => l.startsWith('data: '));
        buffer = buffer.slice(end + 2);
        if (!line) continue;
        const ev = JSON.parse(line.slice(6));
        if (ev.error) throw new Error(ev.error);
        if (ev.token) onToken(ev.token);
        if (ev.done) return;
      }
    }
  }

  // --------------------------------------------------------------- pager ---

  function renderPager() {
    const n = state.filtered;
    const first = n ? (state.page - 1) * state.pageSize + 1 : 0;
    const last = Math.min(state.page * state.pageSize, n);
    $('count').textContent = n ? `${fmt.format(first)}\u2013${fmt.format(last)} of ${fmt.format(n)} findings` : '';
    $('page').textContent = `${state.page} / ${state.pages}`;
    $('prev').disabled = state.page <= 1;
    $('next').disabled = state.page >= state.pages;
    $('page-size').value = String(state.pageSize);
  }

  function goPage(delta) {
    const p = state.page + delta;
    if (p < 1 || p > state.pages) return;
    state.page = p;
    state.current = 0;
    state.open.clear();
    loadRows();
  }

  // ---------------------------------------------------------- data sheet ---

  function openData() {
    renderData();
    if (!$('data-dialog').open) $('data-dialog').showModal();
  }

  function renderData() {
    const s = state.status;
    const g = s.genome;
    const date = (iso) => (iso ? new Date(iso).toLocaleDateString() : '');
    $('data-body').replaceChildren(
      h('section', {},
        h('h2', { text: 'Your genome' }),
        h('p', { text: g.loaded ? `${fmt.format(g.snps)} SNPs from ${g.source || 'your file'}${g.imported_at ? ', imported ' + date(g.imported_at) : ''}. Importing another file replaces it.` : 'No genome imported yet.' }),
        dropZone(), importReport()),
      h('section', {},
        h('h2', { text: 'Reference data' }),
        s.sources.length
          ? h('table', { class: 'sources' },
            h('thead', {}, h('tr', {}, ['Source', 'Release', 'Records', 'Downloaded'].map((t) => h('th', { text: t })))),
            h('tbody', {}, s.sources.map((src) => h('tr', {},
              h('td', { text: label(src.name) }), h('td', { text: src.version || '\u2014' }),
              h('td', { text: fmt.format(src.records) }), h('td', { text: date(src.updated_at) })))))
          : h('p', { text: 'Nothing downloaded yet.' }),
        h('p', {}, 'Tick the catalogues to download below; your choice is kept for later updates. A catalogue you untick stays in the table above until you replace it, but is no longer updated. ',
          'ClinVar releases monthly. snpdex keeps pathogenic, likely pathogenic, conflicting, risk, drug-response and protective classifications, and leaves out benign and uncertain ones. ',
          'The GWAS Catalog is kept by NHGRI-EBI; snpdex keeps associations with a p-value below 5\u00d710\u207b\u2078 that name one variant and one risk allele. ',
          'SNPedia ratings are written by volunteers and licensed CC BY-NC-SA 3.0, which does not allow commercial use; snpdex keeps only ratings that do not come from ClinVar. ',
          'ClinPGx data is licensed ', h('a', { href: 'https://creativecommons.org/licenses/by-sa/4.0/', target: '_blank', rel: 'noopener noreferrer', text: 'CC BY-SA 4.0' }), '.'),
        updatePanel()));
  }

  // ------------------------------------------------------------- columns ---

  function renderColumnsMenu() {
    $('columns-menu').replaceChildren(...COLUMNS.filter((c) => !c.fixed).map((c) => {
      const box = h('input', { type: 'checkbox' });
      box.checked = !state.hidden.has(c.id);
      box.addEventListener('change', () => {
        if (box.checked) state.hidden.delete(c.id); else state.hidden.add(c.id);
        pref.set('hiddenColumns', [...state.hidden]);
        renderTable();
      });
      return h('label', {}, box, c.label);
    }));
  }

  // ---------------------------------------------------------------- chat ---

  async function loadOllama() {
    try { state.ollama = await request('/api/ollama/status'); } catch (_) { state.ollama = { available: false, models: [], url: '' }; }
    fillModels($('chat-model'));
    if (state.rows.length) renderTable(); // refresh the AI boxes of open rows
  }

  function toggleChat(show) {
    const drawer = $('chat');
    const open = show == null ? drawer.hidden : show;
    drawer.hidden = !open;
    if (!open) return;
    fillModels($('chat-model'));
    $('chat-note').textContent = state.ollama.available
      ? `Uses your 25 most important findings. Runs on Ollama at ${state.ollama.url}.`
      : `Ollama is not reachable at ${state.ollama.url || 'the configured address'}. Start it to use this.`;
    $('chat-input').focus();
  }

  function addMessage(role, text) {
    const who = role === 'user' ? 'You' : role === 'error' ? 'Error' : 'Assistant';
    const body = h('span', { text });
    const node = h('div', { class: 'msg ' + role }, h('span', { class: 'who', text: who }), body);
    $('chat-log').append(node);
    $('chat-log').scrollTop = $('chat-log').scrollHeight;
    return body;
  }

  async function sendChat(e) {
    e.preventDefault();
    const input = $('chat-input');
    const text = input.value.trim();
    const model = $('chat-model').value;
    if (!text) return;
    if (!model) { toast('Choose a model first'); return; }
    input.value = '';
    addMessage('user', text);
    state.chat.push({ role: 'user', content: text });
    const body = addMessage('assistant', '\u2026');
    const send = $('chat-form').querySelector('button');
    send.disabled = true;
    let reply = '';
    try {
      await stream('/api/ollama/chat', { model, messages: state.chat.slice(-20) }, (t) => {
        reply += t;
        body.textContent = reply;
        $('chat-log').scrollTop = $('chat-log').scrollHeight;
      });
      state.chat.push({ role: 'assistant', content: reply });
    } catch (err) {
      body.parentElement.className = 'msg error';
      body.parentElement.firstChild.textContent = 'Error';
      body.textContent = err.message;
      state.chat.pop(); // keep the history valid for the next question
    } finally {
      send.disabled = false;
    }
  }

  // ---------------------------------------------------------- shortcuts ---

  function typing(target) {
    return target instanceof HTMLElement && (target.isContentEditable || ['INPUT', 'SELECT', 'TEXTAREA'].includes(target.tagName));
  }

  function closeMenus() {
    for (const [btn, menu] of [['export-btn', 'export-menu'], ['columns-btn', 'columns-menu']]) {
      $(menu).hidden = true;
      $(btn).setAttribute('aria-expanded', 'false');
    }
  }

  function toggleMenu(btn, menu) {
    const show = $(menu).hidden;
    closeMenus();
    $(menu).hidden = !show;
    $(btn).setAttribute('aria-expanded', String(show));
  }

  function onKey(e) {
    if (e.key === 'Escape') {
      closeMenus();
      if (!$('chat').hidden && !document.querySelector('dialog[open]')) toggleChat(false);
      if (typing(e.target)) e.target.blur();
      return;
    }
    if (e.ctrlKey || e.metaKey || e.altKey || typing(e.target) || document.querySelector('dialog[open]')) return;
    if (!hasResults() && !['?', 'd', 'a'].includes(e.key)) return;
    const f = state.rows[state.current];
    switch (e.key) {
      case '/': e.preventDefault(); $('q').focus(); break;
      case 'j': move(1); break;
      case 'k': move(-1); break;
      case 'Enter': case ' ': if (e.target.closest && e.target.closest('tr.item, body')) { e.preventDefault(); toggle(state.current); } break;
      case 'o': if (f) window.open(f.url, '_blank', 'noopener,noreferrer'); break;
      case '[': goPage(-1); break;
      case ']': goPage(1); break;
      case '1': setSource(''); break;
      case '2': setSource('clinvar'); break;
      case '3': setSource('clinpgx'); break;
      case '4': setSource('gwas'); break;
      case '5': if (!$('tab-snpedia').hidden) setSource('snpedia'); break;
      case 'x': resetFilters(); break;
      case 'e': exportAs('csv'); break;
      case 'a': toggleChat(); break;
      case 'd': toggleTheme(); break;
      case '?': $('help-dialog').showModal(); break;
      default: return;
    }
  }

  function exportAs(format) {
    closeMenus();
    window.location.assign('/api/export?' + query({ format }));
  }

  function setTheme(theme) {
    document.documentElement.dataset.theme = theme;
    pref.set('theme', theme);
  }
  const toggleTheme = () => setTheme(document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark');

  // -------------------------------------------------------------- wiring ---

  function bind() {
    let timer = 0;
    $('q').addEventListener('input', (e) => {
      clearTimeout(timer);
      timer = setTimeout(() => { state.filters.q = e.target.value; changed(); }, 250);
    });
    $('f-stars').addEventListener('change', (e) => { state.filters.stars = e.target.value; changed(); });
    $('f-zygosity').addEventListener('change', (e) => { state.filters.zygosity = e.target.value; changed(); });
    $('f-hide-rare').addEventListener('change', (e) => { state.filters.hideRare = e.target.checked; changed(); });
    $('f-chromosome').addEventListener('change', (e) => { state.filters.chromosome = e.target.value; changed(); });
    $('f-category').addEventListener('change', (e) => { state.filters.category = e.target.value; changed(); });
    $('reset-btn').addEventListener('click', resetFilters);
    for (const tab of document.querySelectorAll('.tab')) tab.addEventListener('click', () => setSource(tab.dataset.source));
    $('sort').addEventListener('change', (e) => { state.sort = e.target.value; changed(); });
    $('prev').addEventListener('click', () => goPage(-1));
    $('next').addEventListener('click', () => goPage(1));
    $('page-size').addEventListener('change', (e) => { state.pageSize = Number(e.target.value); pref.set('pageSize', state.pageSize); changed(); });

    $('data-btn').addEventListener('click', openData);
    $('export-btn').addEventListener('click', (e) => { e.stopPropagation(); toggleMenu('export-btn', 'export-menu'); });
    $('columns-btn').addEventListener('click', (e) => { e.stopPropagation(); toggleMenu('columns-btn', 'columns-menu'); });
    for (const b of document.querySelectorAll('[data-export]')) b.addEventListener('click', () => exportAs(b.dataset.export));
    $('print-btn').addEventListener('click', () => { closeMenus(); window.print(); });
    $('chat-btn').addEventListener('click', () => toggleChat());
    $('chat-close').addEventListener('click', () => toggleChat(false));
    $('chat-clear').addEventListener('click', () => { state.chat = []; $('chat-log').replaceChildren(); });
    $('chat-form').addEventListener('submit', sendChat);
    $('chat-input').addEventListener('keydown', (e) => { if (e.key === 'Enter' && !e.shiftKey) { e.preventDefault(); $('chat-form').requestSubmit(); } });
    $('theme-btn').addEventListener('click', toggleTheme);
    $('help-btn').addEventListener('click', () => $('help-dialog').showModal());

    for (const d of document.querySelectorAll('dialog')) d.addEventListener('click', (e) => { if (e.target === d) d.close(); });
    for (const b of document.querySelectorAll('[data-close]')) b.addEventListener('click', () => b.closest('dialog').close());
    document.addEventListener('click', (e) => { if (!e.target.closest('.popover-wrap')) closeMenus(); });
    document.addEventListener('keydown', onKey);
  }

  async function start() {
    setTheme(pref.get('theme', matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light'));
    bind();
    renderColumnsMenu();
    try {
      await refresh();
    } catch (e) {
      $('genome-line').textContent = 'Cannot reach the snpdex server: ' + e.message;
      return;
    }
    loadOllama();
    if (state.status.update.state === 'running') watchUpdate();
  }

  start();
})();
