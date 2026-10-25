
const G = window.GROUPS, R = window.FEYNMAN_RENDER || {entries: {}};
const $ = s => document.querySelector(s);
const esc = s => String(s ?? '').replace(/[&<>"]/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'}[c]));
// index the tree
const nodes = {}, parent = {};
(function walk(list, par) { for (const n of list) { nodes[n.id] = n; parent[n.id] = par; walk(n.children || [], n.id) } })(G.tree, null);
const allMembers = n => [...new Set([...(n.members || []), ...(n.children || []).flatMap(allMembers)])];
const groupOf = {};
for (const n of Object.values(nodes)) if (!(n.children || []).length) for (const m of n.members || []) groupOf[m] ||= n.id;

const svgCache = new Map();
function img(id) {
  if (svgCache.has(id)) return svgCache.get(id);
  const e = R.entries?.[id];
  const s = e?.svg ? 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(e.svg) : '';
  svgCache.set(id, s); return s;
}

$('#stamp').innerHTML = '<span class="chip k">convention stamp</span>' + G.stamp.map(s => `<span class="chip">${esc(s)}</span>`).join('');

let sel = location.hash.slice(1) || 'root';
const open = new Set(['root', 's13', 's22', 'inputs']);

function statusDot(id) { if (nodeConflicts(id)) return 'incorrect'; return rec(id).status; }
function renderNav() {
  const row = (n, depth) => {
    const kids = n.children || [], has = kids.length > 0, cnt = allMembers(n).length;
    return `<div class="tnode ${n.id === sel ? 'sel' : ''}" data-id="${n.id}"><span class="tw" data-tog="${has ? n.id : ''}">${has ? (open.has(n.id) ? '▾' : '▸') : ''}</span>
      <span class="dot ${statusDot(n.id)}"></span><span class="tt" title="${esc(n.title)}">${esc(n.title)}</span>${cnt ? `<span class="ct">${cnt}</span>` : ''}</div>
      ${has && open.has(n.id) ? `<div class="kids">${kids.map(k => row(k, depth + 1)).join('')}</div>` : ''}`;
  };
  $('#nav').innerHTML = `<div class="navhead">Divergence-cancelling hierarchy</div>${row(G.tree[0], 0)}<div class="navhead">Supporting calculations</div>${row(G.tree[1], 0)}`;
  $('#nav').querySelectorAll('.tnode').forEach(el => el.onclick = e => {
    const t = e.target.closest('[data-tog]')?.dataset.tog;
    if (t) { open.has(t) ? open.delete(t) : open.add(t); renderNav(); return }
    select(el.dataset.id);
  });
}
function select(id) { flushPending(); sel = id; let p = parent[id]; while (p) { open.add(p); p = parent[p] } history.replaceState(null, '', '#' + id); renderNav(); renderMain(); $('main').scrollTop = 0 }

const srcLink = (p, exists = true) => p ? `<span class="file-ref"><a class="src" data-src="${esc(p)}" href="#">${esc(p)}</a><span class="file-actions"><button data-native="reveal" data-path="${esc(p)}" ${!ready ? 'disabled' : ''}>File manager</button><button data-native="default" data-path="${esc(p)}" ${!ready || !exists ? 'disabled' : ''}>Default app</button></span></span>` : '';
const viewNote = s => String(s || '').replace(/run the commands below to create them\./gi, 'Generate results separately with your native tools.');
function crumbs(id) { const c = []; let p = parent[id]; while (p) { c.unshift(p); p = parent[p] } return c.map(x => `<a data-go="${x}">${esc(nodes[x].title)}</a>`).join(' / ') }

function renderMain() {
  const n = nodes[sel] || G.tree[0], r = rec(n.id), mem = allMembers(n);
  const direct = n.members || [];
  const calculationFolders = [...new Set(mem.map(m => G.diagrams[m]?.commandCwd || '.'))];
  const calculationFolder = calculationFolders.length === 1 ? calculationFolders[0] : '.';
  const rolesOrder = ['bare', 'CT1', 'ST', 'DT', 'CT2', ''];
  const byRole = {}; for (const m of direct) (byRole[G.diagrams[m]?.role || ''] ||= []).push(m);
  const present = mem.filter(m => G.diagrams[m]?.resultExists).length;
  const checks = n.checks || [];
  const nPass = checks.filter((c, i) => r.checks[checkId(n.id, i)] === 'pass').length, nFail = checks.filter((c, i) => r.checks[checkId(n.id, i)] === 'fail').length;
  $('#main').innerHTML = `
   <div class="crumb">${crumbs(n.id) || 'Total'}</div>
   <h1>${esc(n.title)}</h1><span class="lvl">${esc(n.level)}</span>
   ${mem.length && !present ? `<div class="banner">None of the ${mem.length} result files under this node is in the package (${esc(G.package)}). This page indexes files and review evidence. Calculations run separately in native tools; group values are not computed here.</div>` : ''}
   <div class="grid2"><div>
    <div class="cancel"><b>What cancels here.</b> ${esc(n.cancels)}</div>
    ${(n.values || []).length ? `<div class="card"><h2>Values</h2><table>${n.values.map(v => `<tr>
      <td style="width:34%"><b>${esc(v.label)}</b>${v.note ? `<div class="note">${esc(viewNote(v.note))}</div>` : ''}</td>
      <td class="v">${esc(v.value)}</td><td><span class="pill ${v.status}">${v.status === 'expected' ? 'not generated' : v.status}</span></td>
      <td>${srcLink(v.source)}</td></tr>`).join('')}</table></div>` : ''}
    ${(n.children || []).length ? `<div class="card"><h2>Parts (${n.children.length})</h2><div class="kidcards">${n.children.map(k => {
      const km = allMembers(k), roles = {}; km.forEach(m => { const ro = G.diagrams[m]?.role || 'graph'; roles[ro] = (roles[ro] || 0) + 1 });
      const v = (k.values || []).find(x => x.status !== 'expected');
      return `<div class="kc" data-go="${k.id}"><div class="t"><span class="dot ${statusDot(k.id)}" style="display:inline-block;margin-right:6px"></span>${esc(k.title)}</div>
        <div class="s">${km.length ? Object.entries(roles).map(([a, b]) => `${b} ${esc(a)}${a === "graph" && b > 1 ? "s" : ""}`).join(' · ') : 'no indexed drawings'}${v ? ` · <b>${esc(v.value)}</b>` : ''}</div></div>`
    }).join('')}</div></div>` : ''}
    ${direct.length ? diagramsCard(direct, byRole, rolesOrder) : ''}
   </div><div>
    <div class="card"><h2>Checks</h2><div class="prog"><span><b>${nPass}</b> pass</span><span><b>${nFail}</b> fail</span><span><b>${checks.length - nPass - nFail}</b> open</span></div>
     ${checks.map((c, i) => { const s = r.checks[checkId(n.id, i)] || 'pending'; return `<div class="check"><span class="tri" data-ci="${checkId(n.id, i)}">${['pending', 'pass', 'fail'].map(x => `<button class="${s === x ? 'on ' + x : ''}" data-v="${x}">${checkLabel(x)}</button>`).join('')}</span>
       <span>${esc(c.text)}</span>${c.ref ? `<span class="ref">${esc(c.ref)}</span>` : ''}${conflictBox(n.id, 'check:' + checkId(n.id, i))}</div>` }).join('') || '<div class="note">No checks defined.</div>'}
    </div>
    <div class="card"><h2>Review</h2>
     <label class="f" for="rv">Reviewer</label><input type="text" id="rv" maxlength="1000" value="${esc(r.reviewer)}" placeholder="Name or team">
     ${conflictBox(n.id, 'reviewer')}<label class="f" for="rs">Status</label><select id="rs">${Core.statuses.map(x => `<option value="${x}" ${r.status === x ? 'selected' : ''}>${Core.statusLabel(x)}</option>`).join('')}</select>
     ${conflictBox(n.id, 'status')}<label class="f" for="rn">Evidence / questions</label><textarea id="rn" maxlength="1000000" placeholder="Residuals, result paths, open questions">${esc(r.notes)}</textarea>
     ${conflictBox(n.id, 'notes')}<div class="note" id="review-save-state" style="margin-top:8px"></div>
    </div>
    ${mem.length ? `<div class="card"><h2>File index</h2><div class="note">Open sources and results with your system tools. Source files open in a text editor.</div>
      <button data-native="reveal" data-path="${esc(calculationFolder)}" ${!ready ? 'disabled' : ''}>Open calculation folder</button>
      ${direct.length ? `<details><summary>Indexed files (${new Set(direct.flatMap(m => [G.diagrams[m].source, G.diagrams[m].result]).filter(Boolean)).size})</summary>${[...new Set(direct.flatMap(m => [G.diagrams[m].source, G.diagrams[m].result]).filter(Boolean))].map(p => `<div class="indexed-file">${srcLink(p, filePresent(p))}</div>`).join('')}</details>` : ''}</div>` : ''}
   </div></div>`;
  bindMain(n); syncStatus();
}
function dcard(m) {
  const d = G.diagrams[m];
  return `<div class="dcard" data-diag="${m}">
    ${img(m) ? `<img src="${img(m)}" alt="${esc(d.name)}" loading="lazy">` : '<div class="note">drawing unavailable</div>'}
    ${d.role ? `<span class="role ${esc(d.role)}">${esc(d.role)}</span>` : ''}<div class="nm" title="${esc(d.name)}">${esc(d.name)}</div>
    <span class="pill ${d.resultExists ? 'present' : 'missing'}">${d.resultExists ? 'result present' : 'result not generated'}</span></div>`;
}
function diagramsCard(direct, byRole, order) {
  const roles = order.filter(ro => byRole[ro]);
  const sub = roles.includes('CT1') || roles.includes('CT2');
  if (!sub) return `<div class="card"><h2>Diagrams (${direct.length})</h2>${roles.map(ro => `
    ${ro ? `<div class="rolehead">${esc(roleLabel(ro))} · ${byRole[ro].length}</div>` : ''}<div class="members">${byRole[ro].map(dcard).join('')}</div>`).join('')}</div>`;
  // subtraction ledger: bare + CT1 + CT2 side by side
  return `<div class="card"><h2>Diagrams (${direct.length}) · bare + counterterms</h2><div class="ledger" style="grid-template-columns:${roles.map(() => 'minmax(0,1fr)').join(' auto ')}">
    ${roles.map((ro, i) => `${i ? '<div class="plus">+</div>' : ''}<div><div class="rolehead">${esc(roleLabel(ro))} · ${byRole[ro].length}</div>
      <div class="stack">${byRole[ro].map(dcard).join('')}</div></div>`).join('')}</div>
    <div class="note" style="margin-top:10px">= only a local overall pole; finite after the group's own MS-bar subtraction</div></div>`;
}
function roleLabel(ro) { return {bare: 'bare graphs', CT1: 'CT1 · minus the one-loop τ-subloop pole', CT2: 'CT2 · minus the two-loop subgraph pole', ST: 'single trace', DT: 'double trace'}[ro] || ro }
function bindMain(n) {
  $('#main').querySelectorAll('[data-go]').forEach(el => el.onclick = () => select(el.dataset.go));
  $('#main').querySelectorAll('[data-diag]').forEach(el => el.onclick = () => showDiagram(el.dataset.diag));
  $('#main').querySelectorAll('.tri').forEach(el => el.onclick = e => {
    const v = e.target.dataset.v; if (!v || !ready || busy) return;
    flushPending(); commit(n.id, 'check:' + el.dataset.ci, v); renderNav(); renderMain();
  });
  $('#rv').oninput = e => stage(n.id, 'reviewer', e.target.value);
  $('#rs').onchange = e => { flushPending(); commit(n.id, 'status', e.target.value); renderNav(); renderMain(); };
  $('#rn').oninput = e => stage(n.id, 'notes', e.target.value);
  $('#main').querySelectorAll('input,textarea,select,.tri button').forEach(el => el.disabled = !ready || busy);
}
function showDiagram(id) {
  const d = G.diagrams[id], g = groupOf[id];
  $('#dtitle').textContent = d.name;
  $('#dbody').innerHTML = `<div><div class="big">${img(id) ? `<img src="${img(id)}" alt="">` : 'drawing unavailable'}</div>
     <details style="margin-top:10px"><summary>Exact configuration</summary><pre>${esc(JSON.stringify(d.configuration, null, 1))}</pre></details></div>
   <div><div class="kv">
     <div>Role</div><div>${d.role ? `<span class="role ${esc(d.role)}">${esc(roleLabel(d.role))}</span>` : esc(d.setTitle)}</div>
     <div>Group</div><div>${g ? `<a class="src" data-go="${g}">${esc(nodes[g].title)}</a>` : '—'}</div>
     <div>Set</div><div>${esc(d.setTitle)}</div>
     <div>Source</div><div>${srcLink(d.source, d.sourceExists !== false)}</div>
     <div>Result</div><div><span class="pill ${d.resultExists ? 'present' : 'missing'}">${d.resultExists ? 'present' : 'not generated'}</span><br>${srcLink(d.result, d.resultExists)}</div>
   </div>
   <div class="card" style="margin-top:14px"><h2>Value</h2>${d.resultExists ? `Open the result file above.` : `<div class="note">This graph alone is divergent; its finite part is defined only together with its group. The group value and checks live on the group page.</div>`}</div>
   </div>`;
  $('#dbody').querySelectorAll('[data-go]').forEach(el => el.onclick = () => { $('#dlg').close(); select(el.dataset.go) });
  $('#dlg').showModal();
}
$('#dclose').onclick = () => $('#dlg').close();

const Core = window.ReviewCore;
const params = new URLSearchParams(location.search);
const token = params.get('token') || '';
let target = params.get('file') || 'default', revision = 'missing', activePath = 'indexdat.dat';
let review = null, catalog = null, stateIndex = new Map(), baseline = '', savedAt = '';
let ready = false, busy = false, dirty = false, importMode = '', importCandidate = null;
const pending = new Map();
let sourcePath = '', sourceRequest = 0;

function checkId(node, i) { return catalog?.checks[node]?.[i] || 'unloaded-' + i; }
function state(node, name) {
  const key = JSON.stringify([node, name]);
  if (pending.has(key)) return {value: pending.get(key).value, heads: [], conflict: false};
  return Core.field(stateIndex, node, name);
}
function rec(id) {
  return {reviewer: state(id, 'reviewer').value, status: state(id, 'status').value, notes: state(id, 'notes').value,
    checks: Object.fromEntries((catalog?.checks[id] || []).map(k => [k, state(id, 'check:' + k).value]))};
}
function nodeConflicts(id) {
  return [...stateIndex.values()].some(heads => heads[0].node === id && Core.field(stateIndex, id, heads[0].field).conflict);
}
function checkLabel(value) { return {pending: 'Open', pass: 'Pass', fail: 'Fail'}[value]; }
function conflictBox(node, name) {
  const s = state(node, name);
  if (!s.conflict) return '';
  return `<div class="conflict" data-field="${esc(name)}"><b>Conflicting reviews — choose a value or edit this field.</b>${s.heads.map(e => `<div><p>${esc(e.actor || 'Unnamed reviewer')} · ${esc(new Date(e.at).toLocaleString())}</p><pre>${esc((name === 'status' ? Core.statusLabel(e.value) : name.startsWith('check:') ? checkLabel(e.value) : e.value) || '(empty)')}</pre><button data-resolve="${e.id}">Use this value</button></div>`).join('')}</div>`;
}
function filePresent(path) {
  const d = Object.values(G.diagrams).find(d => d.result === path);
  if (d) return d.resultExists;
  const source = Object.values(G.diagrams).find(d => d.source === path);
  return source ? source.sourceExists !== false : true;
}
function setDetailsExpanded(expanded) {
  $('#stamp').hidden = $('#review-status').hidden = !expanded;
  const button = $('#toggle-details');
  button.setAttribute('aria-expanded', String(expanded));
  button.textContent = expanded ? 'Collapse details ▴' : 'Show details ▾';
  button.title = expanded ? 'Hide convention stamps and file status' : 'Show convention stamps and file status';
}
$('#toggle-details').onclick = () => setDetailsExpanded($('#review-status').hidden);
function tell(message, error = false) {
  $('#notice').textContent = message;
  $('#notice').className = error ? '' : 'info';
  $('#notice').hidden = !message;
  // Failed saves and other errors must remain visible even after collapsing.
  if (error && message && $('#review-status').hidden) setDetailsExpanded(true);
}
function syncStatus() {
  const message = !ready ? 'File connection unavailable — reviews are read-only.' :
    dirty ? 'Unsaved changes · ' + activePath : revision === 'missing' ? 'New review — click Save to create ' + activePath :
      'Saved · ' + activePath + (savedAt ? ' · ' + new Date(savedAt).toLocaleString() : '');
  $('#file-status').textContent = message;
  const local = $('#review-save-state');
  if (local) local.textContent = message;
  $('#save').disabled = !ready || busy || (!dirty && revision !== 'missing');
  $('#save-as').disabled = !ready || busy;
  $('#import-menu').disabled = !ready || busy;
  $('#merge-disk').disabled = !ready || busy;
  const conflicts = ready ? Core.conflicts(review) : [];
  $('#conflict-summary').hidden = !conflicts.length;
  const affected = [...new Set(conflicts.map(c => c[0].node))];
  $('#conflict-summary').innerHTML = conflicts.length ? `${conflicts.length} unresolved field conflict(s). All versions will be retained when saved. ` +
    affected.map(id => `<button data-conflict-node="${esc(id)}">${esc(nodes[id].title)}</button>`).join('') : '';
}
function setBusy(value) {
  busy = value;
  $('#main').inert = value;
  $('#nav').inert = value;
  $('#dlg').inert = value;
  $('#srcdlg').inert = value;
  $('#main').querySelectorAll('input,textarea,select,.tri button').forEach(el => el.disabled = !ready || value);
  syncStatus();
}
function changed() {
  stateIndex = Core.index(review);
  dirty = pending.size > 0 || Core.canonical(review) !== baseline;
  syncStatus();
}
function commit(node, name, value) {
  if (!ready) return;
  Core.set(review, node, name, value, rec(node).reviewer);
  changed();
}
function stage(node, name, value) {
  if (!ready || busy) return;
  pending.set(JSON.stringify([node, name]), {node, name, value});
  dirty = true;
  // The typed text is the reviewer's explicit replacement for a conflicted field.
  $('#main').querySelectorAll('.conflict').forEach(el => { if (el.dataset.field === name) el.hidden = true; });
  syncStatus();
}
function flushPending() {
  if (!review) return;
  const edits = [...pending.values()];
  pending.clear();
  for (const e of edits) commit(e.node, e.name, e.value);
  changed();
}
async function api(route, data) {
  const options = {headers: {'X-Review-Token': token}};
  if (data !== undefined) { options.method = 'POST'; options.headers['Content-Type'] = 'application/json'; options.body = JSON.stringify(data); }
  const response = await fetch(route, options);
  const result = await response.json();
  if (!response.ok) { const error = new Error(result.error || 'Local operation failed.'); error.status = response.status; throw error; }
  return result;
}
function applyPresence(present) {
  for (const [id, exists] of Object.entries(present)) if (G.diagrams[id]) G.diagrams[id].resultExists = exists;
}
async function init() {
  if (location.protocol === 'file:' || !token) {
    tell('Offline browsing: source links show the bundled text snapshot. To save reviews or open native applications, run python launcher.py (Windows) or python3 launcher.py (macOS / Linux), then use the page it opens.');
    renderNav(); renderMain(); return;
  }
  try {
    const loaded = await api('/api/load?target=' + encodeURIComponent(target));
    catalog = loaded.catalog;
    review = Core.clone(Core.validate(loaded.document, catalog));
    revision = loaded.revision; activePath = loaded.path; savedAt = review.savedAt || '';
    baseline = Core.canonical(review); stateIndex = Core.index(review); ready = true;
    applyPresence(loaded.present);
    $('#platform').textContent = loaded.system;
    tell(revision === 'missing' ? 'New review. Save creates indexdat.dat in the review folder.' : 'Loaded from the local data file.');
  } catch (error) { tell('Could not load review data: ' + error.message + ' The disk file has not been changed.', true); }
  renderNav(); renderMain();
}
async function saveReview(asNew) {
  if (!ready || busy) return;
  flushPending(); setBusy(true);
  try {
    Core.validate(review, catalog);
    tell(asNew ? 'Choose a location in the system Save as dialog...' : 'Saving to disk...');
    const result = await api(asNew ? '/api/save-as' : '/api/save', {target, revision, document: review});
    if (result.cancelled) { tell('Save as cancelled. Changes remain unsaved.'); return; }
    target = result.target; revision = result.revision; activePath = result.path; savedAt = result.savedAt;
    review.savedAt = savedAt; baseline = Core.canonical(review); dirty = false;
    const url = new URL(location.href); url.searchParams.set('file', target); history.replaceState(null, '', url);
    $('#merge-disk').hidden = true;
    tell('Saved to ' + activePath);
  } catch (error) {
    tell('Save failed: ' + error.message, true);
    if (error.status === 409) $('#merge-disk').hidden = false;
  } finally { setBusy(false); }
}
$('#save').onclick = () => saveReview(false);
$('#save-as').onclick = () => saveReview(true);
$('#merge-disk').onclick = async () => {
  if (!ready || busy) return;
  flushPending(); setBusy(true);
  try {
    const latest = await api('/api/load?target=' + encodeURIComponent(target));
    if (!latest.exists) throw new Error('The saved file was deleted. Use Save as to choose a new destination.');
    const merged = Core.merge(review, latest.document, catalog);
    review = merged; revision = latest.revision; baseline = Core.canonical(latest.document);
    applyPresence(latest.present); changed();
    $('#merge-disk').hidden = true; renderNav(); renderMain();
    tell('Merged the latest disk file. Resolve any conflicts, then click Save.');
  } catch (error) { tell('Could not merge the disk file: ' + error.message, true); }
  finally { setBusy(false); }
};
$('#import-menu').onchange = e => {
  if (!e.target.value || busy) return;
  importMode = e.target.value; e.target.value = ''; $('#import-file').click();
};
$('#import-file').onchange = async e => {
  const file = e.target.files[0]; e.target.value = '';
  if (!file || !ready || busy) return;
  flushPending(); setBusy(true);
  try {
    if (file.size > 32 * 1024 * 1024) throw new Error('File exceeds the 32 MiB limit.');
    const parsed = JSON.parse((await file.text()).replace(/^\uFEFF/, ''));
    const legacy = parsed.schema === 1;
    const incoming = legacy ? await Core.migrateLegacy(parsed, catalog) : Core.validate(parsed, catalog);
    const candidate = importMode === 'merge' ? Core.merge(review, incoming, catalog) : Core.clone(incoming);
    await api('/api/validate', {document: candidate});
    importCandidate = candidate;
    $('#import-title').textContent = importMode === 'merge' ? 'Merge review' : 'Overwrite current review';
    $('#import-summary').textContent = file.name + '\n' + candidate.events.length + ' revisions; ' + Core.conflicts(candidate).length + ' unresolved field conflict(s).\n' +
      (importMode === 'merge' ? 'Both histories are retained. Concurrent changes to the same field require a choice.' : 'This replaces all current review content, including unsaved edits.');
    $('#import-warning').textContent = 'The active disk file is unchanged until you click Save.' + (legacy ? '\nLegacy file: dataset and check order cannot be verified. Imported non-default statuses and check decisions require explicit confirmation.' : '');
    $('#import-dialog').showModal();
  } catch (error) { importCandidate = null; tell('Import rejected: ' + error.message + ' Current review data is unchanged.', true); }
  finally { setBusy(false); }
};
$('#import-apply').onclick = () => {
  if (!importCandidate) return;
  review = importCandidate; importCandidate = null; changed();
  $('#import-dialog').close(); renderNav(); renderMain(); tell('Import applied in memory. Click Save to write the current file.');
};
$('#import-cancel').onclick = () => { importCandidate = null; $('#import-dialog').close(); };
$('#import-dialog').addEventListener('cancel', () => { importCandidate = null; });

async function nativeOpen(path, action) {
  if (!ready || busy) return;
  try { const result = await api('/api/open', {path, action}); tell(result.message); }
  catch (error) { tell('Could not open file: ' + error.message, true); }
}
async function showSource(path) {
  const request = ++sourceRequest;
  const snapshot = window.SOURCES || {};
  // Older Windows snapshots used backslashes; both forms identify the same text.
  const key = path.replace(/\\/g, '/');
  const bundled = Object.hasOwn(snapshot, key) ? snapshot[key] : snapshot[key.replace(/\//g, '\\')];
  try {
    let text, mode;
    if (location.protocol !== 'file:' && token) {
      // Source viewing does not depend on successfully loading review records.
      try {
        text = (await api('/api/source', {path})).text;
        mode = 'Live local file · plain text';
      } catch (error) {
        if (typeof bundled !== 'string') throw error;
        text = bundled;
        mode = 'Live file unavailable (' + error.message + '). Showing bundled snapshot; it may be out of date.';
      }
    } else {
      if (typeof bundled !== 'string') throw new Error('This file is not in the bundled text snapshot. Open it in your text editor, or run launcher.py to read the live file.');
      text = bundled;
      mode = 'Bundled text snapshot · may differ from the current file. Refresh with build_groups.py or run launcher.py for live text.';
    }
    if (request !== sourceRequest) return;
    sourcePath = path;
    $('#srctitle').textContent = path;
    $('#srcmode').textContent = mode;
    $('#srcmanager').disabled = $('#srcdefault').disabled = !ready;
    $('#srcbody').innerHTML = `<table class="code">${text.split('\n').map((line, i) => `<tr><td class="ln">${i + 1}</td><td>${esc(line) || ' '}</td></tr>`).join('')}</table>`;
    if (!$('#srcdlg').open) $('#srcdlg').showModal();
    $('#srcbody').scrollTop = 0;
  } catch (error) { if (request === sourceRequest) tell(error.message, true); }
}
$('#srcclose').onclick = () => { ++sourceRequest; $('#srcdlg').close(); };
$('#srcmanager').onclick = () => nativeOpen(sourcePath, 'reveal');
$('#srcdefault').onclick = () => nativeOpen(sourcePath, 'default');
document.addEventListener('click', e => {
  const source = e.target.closest('[data-src]');
  if (source) { e.preventDefault(); showSource(source.dataset.src); return; }
  const native = e.target.closest('[data-native]');
  if (native) { nativeOpen(native.dataset.path, native.dataset.native); return; }
  const resolve = e.target.closest('[data-resolve]');
  if (resolve && ready && !busy) {
    const candidate = review.events.find(event => event.id === resolve.dataset.resolve);
    if (candidate) { flushPending(); commit(candidate.node, candidate.field, candidate.value); renderNav(); renderMain(); }
    return;
  }
  const go = e.target.closest('[data-conflict-node]');
  if (go && !busy) select(go.dataset.conflictNode);
});
window.addEventListener('beforeunload', e => { if (dirty || busy) { e.preventDefault(); e.returnValue = ''; } });
document.addEventListener('keydown', e => {
  if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 's') { e.preventDefault(); saveReview(e.shiftKey); }
});
init();
