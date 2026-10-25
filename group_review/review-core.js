/* Versioned review history. No storage, DOM, clock ordering, or network access. */
(function (root) {
  'use strict';
  // Stable on-disk identifiers shared with existing Group Review data readers.
  const FORMAT = 'fourloop.grouped-review';
  const statuses = ['unconfirmed', 'confirmed', 'incorrect'];
  const legacyStatuses = {unassigned: 'unconfirmed', assigned: 'unconfirmed', 'in review': 'unconfirmed', verified: 'confirmed', issue: 'incorrect'};
  const statusValue = value => Object.hasOwn(legacyStatuses, value) ? legacyStatuses[value] : value;
  const statusLabel = value => ({unconfirmed: 'Pending', confirmed: 'Verified', incorrect: 'Issue'})[statusValue(value)];
  const eventValue = event => event.field === 'status' ? statusValue(event.value) : event.value;
  const checks = ['pending', 'pass', 'fail'];
  const uuid = /^[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}$/i;
  const object = x => !!x && typeof x === 'object' && !Array.isArray(x);
  const canonical = x => JSON.stringify(x, (_, v) => object(v)
    ? Object.fromEntries(Object.keys(v).sort().map(k => [k, v[k]])) : v);
  const clone = x => JSON.parse(JSON.stringify(x));
  const fail = message => { throw new Error(message); };
  function validate(doc, catalog) {
    if (!object(doc) || doc.format !== FORMAT || doc.schema !== 2 || doc.project !== 'FourLoop grouped review')
      fail('Not a supported version 2 review file. The original file has not been changed.');
    if (!object(doc.dataset) || doc.dataset.id !== catalog.dataset.id || doc.dataset.package !== catalog.dataset.package)
      fail('This review belongs to a different dataset. Its checks cannot be applied to this package.');
    if (!uuid.test(doc.documentId) || typeof doc.createdAt !== 'string' || !Number.isFinite(Date.parse(doc.createdAt)))
      fail('Invalid document metadata.');
    if (!Array.isArray(doc.events) || doc.events.length > 50000) fail('Invalid or oversized review history.');
    const events = new Map();
    for (const e of doc.events) {
      if (!object(e) || typeof e.id !== 'string' || !uuid.test(e.id) || events.has(e.id)) fail('Invalid or duplicate revision ID.');
      if (typeof e.node !== 'string' || !Object.hasOwn(catalog.checks, e.node)) fail('Unknown review node.');
      if (typeof e.field !== 'string' || !['reviewer', 'status', 'notes', ...catalog.checks[e.node].map(k => 'check:' + k)].includes(e.field))
        fail('Unknown review field or check ID.');
      if (typeof e.value !== 'string' || e.value.length > (e.field === 'notes' ? 1000000 : 1000)) fail('Invalid review value.');
      if (e.field === 'status' && !statuses.includes(statusValue(e.value))) fail('Invalid review status.');
      if (e.field.startsWith('check:') && !checks.includes(e.value)) fail('Invalid check status.');
      if (typeof e.actor !== 'string' || e.actor.length > 1000 || typeof e.at !== 'string' || !Number.isFinite(Date.parse(e.at)))
        fail('Invalid revision metadata.');
      if (!Array.isArray(e.parents) || e.parents.some(p => typeof p !== 'string') || new Set(e.parents).size !== e.parents.length)
        fail('Invalid revision ancestry.');
      events.set(e.id, e);
    }
    // Kahn's algorithm avoids recursion limits for long editing histories.
    const children = new Map(), indegree = new Map();
    for (const e of doc.events) {
      indegree.set(e.id, e.parents.length);
      for (const p of e.parents) {
        const prev = events.get(p);
        if (!prev || prev.node !== e.node || prev.field !== e.field || p === e.id) fail('Broken revision ancestry.');
        if (!children.has(p)) children.set(p, []);
        children.get(p).push(e.id);
      }
    }
    const queue = [...indegree].filter(([, n]) => n === 0).map(([id]) => id);
    for (let i = 0; i < queue.length; i++) for (const id of children.get(queue[i]) || []) {
      indegree.set(id, indegree.get(id) - 1);
      if (!indegree.get(id)) queue.push(id);
    }
    if (queue.length !== events.size) fail('Cyclic revision history.');
    return doc;
  }
  function index(doc) {
    const fields = new Map(), superseded = new Set(doc.events.flatMap(e => e.parents));
    for (const e of doc.events) if (!superseded.has(e.id)) {
      const key = JSON.stringify([e.node, e.field]);
      if (!fields.has(key)) fields.set(key, []);
      fields.get(key).push(e);
    }
    for (const heads of fields.values()) heads.sort((a, b) => a.id.localeCompare(b.id));
    return fields;
  }
  function field(idx, node, name) {
    const heads = idx.get(JSON.stringify([node, name])) || [];
    const values = [...new Set(heads.map(eventValue))];
    const fallback = name === 'status' ? 'unconfirmed' : name.startsWith('check:') ? 'pending' : '';
    return {heads, conflict: values.length > 1, value: values.length === 1 ? values[0] : fallback};
  }
  function set(doc, node, name, value, actor = '') {
    if (name === 'status') {
      value = statusValue(value);
      if (!statuses.includes(value)) fail('Invalid review status.');
    }
    const current = field(index(doc), node, name);
    if (!current.conflict && current.value === value) return false;
    doc.events.push({id: globalThis.crypto.randomUUID(), node, field: name, value,
      actor, at: new Date().toISOString(), parents: current.heads.map(e => e.id).sort()});
    return true;
  }
  function merge(local, incoming, catalog) {
    validate(local, catalog); validate(incoming, catalog);
    const events = new Map(local.events.map(e => [e.id, e]));
    for (const e of incoming.events) {
      if (events.has(e.id) && canonical(events.get(e.id)) !== canonical(e)) fail('A revision ID was reused with different content.');
      events.set(e.id, e);
    }
    const result = {...clone(local), events: [...events.values()].map(clone).sort((a, b) => a.id.localeCompare(b.id))};
    return validate(result, catalog);
  }
  function conflicts(doc) {
    return [...index(doc).values()].filter(heads => new Set(heads.map(eventValue)).size > 1);
  }
  // Legacy exports have no dataset/check identifiers. Preserve their values as
  // explicitly unverified candidates, never silently turn old passes into passes.
  async function migrateLegacy(legacy, catalog) {
    if (!object(legacy) || legacy.schema !== 1 || legacy.project !== 'FourLoop grouped review' || !object(legacy.records))
      fail('Not a supported review file.');
    const stableId = async data => {
      const bytes = await globalThis.crypto.subtle.digest('SHA-256', new TextEncoder().encode(canonical(data)));
      const hex = [...new Uint8Array(bytes)].map(b => b.toString(16).padStart(2, '0')).join('');
      return `${hex.slice(0, 8)}-${hex.slice(8, 12)}-${hex.slice(12, 16)}-${hex.slice(16, 20)}-${hex.slice(20, 32)}`;
    };
    const doc = {format: FORMAT, schema: 2, project: 'FourLoop grouped review', dataset: clone(catalog.dataset),
      documentId: await stableId(['legacy-document', catalog.dataset.id, legacy.records]), createdAt: new Date().toISOString(), events: []};
    for (const [node, r] of Object.entries(legacy.records)) {
      if (!Object.hasOwn(catalog.checks, node) || !object(r) || !object(r.checks) ||
          typeof r.reviewer !== 'string' || typeof r.notes !== 'string' || !statuses.includes(statusValue(r.status))) fail('Invalid legacy record.');
      for (const [key, value] of Object.entries(r.checks)) {
        if (!/^(0|[1-9]\d*)$/.test(key) || !catalog.checks[node][Number(key)] || !checks.includes(value)) fail('Invalid legacy check.');
      }
      if (r.updated != null && (typeof r.updated !== 'number' || !Number.isFinite(r.updated))) fail('Invalid legacy timestamp.');
      const at = new Date(r.updated || 0).toISOString();
      const add = async (name, value, actor) => {
        const event = {node, field: name, value, actor, at, parents: []};
        event.id = await stableId(['legacy-revision', catalog.dataset.id, event]);
        doc.events.push(event);
      };
      if (r.reviewer) await add('reviewer', r.reviewer, r.reviewer);
      if (r.notes) await add('notes', r.notes, r.reviewer);
      const candidates = [['status', r.status, 'unassigned'], ...Object.entries(r.checks).map(([i, v]) => ['check:' + catalog.checks[node][Number(i)], v, 'pending'])];
      for (const [name, value, fallback] of candidates) if (value !== fallback) {
        await add(name, value, r.reviewer);
        await add(name, fallback, 'Legacy import: dataset and check order unverified');
      }
    }
    return validate(doc, catalog);
  }
  const api = {FORMAT, statuses, statusValue, statusLabel, checks, canonical, clone, validate, index, field, set, merge, conflicts, migrateLegacy};
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.ReviewCore = api;
})(globalThis);
