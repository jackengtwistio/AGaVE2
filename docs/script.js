'use strict';
const RESULTS_DIR = './sample-results/';
const $ = (id) => document.getElementById(id);
let records = [],
    groups = new Map(),
    selected = null,
    parsed = null,
    offset = 0,
    loadVersion = 0;
function status(msg, error = false) {
    $('status').textContent = msg;
    $('status').classList.toggle('error', error);
}
function option(value, label) {
    return new Option(label, value);
}
function fmt(x) {
    return Number(x).toLocaleString('en-US');
}
function parsePAF(text) {
    let rows = [],
        invalid = 0,
        missing = 0;
    for (const line of text.split(/\r?\n/)) {
        if (!line.trim() || line.startsWith('#')) continue;
        const f = line.split('\t');
        if (f.length < 12) {
            invalid++;
            continue;
        }
        const [ql, qs, qe, tl, ts, te, m, b, mq] = [1, 2, 3, 6, 7, 8, 9, 10, 11].map((i) =>
            Number(f[i]),
        );
        if (
            ![ql, qs, qe, tl, ts, te, m, b, mq].every(Number.isSafeInteger) ||
            qs < 0 ||
            qe <= qs ||
            qe > ql ||
            ts < 0 ||
            te <= ts ||
            te > tl ||
            b <= 0 ||
            m < 0 ||
            m > b ||
            mq < 0 ||
            mq > 255 ||
            !['+', '-'].includes(f[4])
        ) {
            invalid++;
            continue;
        }
        let cs = f
            .slice(12)
            .find((t) => t.startsWith('cs:Z:'))
            ?.slice(5);
        if (!cs) {
            missing++;
            continue;
        }
        rows.push({
            id: rows.length,
            q: f[0],
            ql,
            qs,
            qe,
            strand: f[4],
            ref: f[5],
            tl,
            ts,
            te,
            m,
            b,
            mq,
            cs,
            secondary: f.includes('tp:A:S'),
        });
    }
    return { rows, invalid, missing };
}
// cs is in reference orientation; query coordinates run backwards on minus strand.
function decode(a) {
    const ops = [];
    let i = 0,
        r = a.ts + 1,
        q = a.strand === '+' ? a.qs + 1 : a.qe,
        dir = a.strand === '+' ? 1 : -1;
    let counts = {
        match: 0,
        mismatch: 0,
        insertion: 0,
        deletion: 0,
        skip: 0,
        unknown: 0,
    };
    const re =
        /^(?:=([A-Za-z]+)|\*([A-Za-z])([A-Za-z])|\+([A-Za-z]+)|-([A-Za-z]+)|~([A-Za-z]{2})(\d+)([A-Za-z]{2})|:(\d+))/;
    while (i < a.cs.length) {
        const m = re.exec(a.cs.slice(i));
        if (!m) throw Error('Unsupported cs operation at offset ' + i);
        i += m[0].length;
        let type,
            ref = '',
            query = '',
            n = 0,
            dr = 0,
            dq = 0;
        if (m[1]) {
            type = 'match';
            ref = query = m[1].toUpperCase();
            n = dr = dq = ref.length;
        } else if (m[2]) {
            type = 'mismatch';
            ref = m[2].toUpperCase();
            query = m[3].toUpperCase();
            n = dr = dq = 1;
        } else if (m[4]) {
            type = 'insertion';
            query = m[4].toUpperCase();
            n = dq = query.length;
        } else if (m[5]) {
            type = 'deletion';
            ref = m[5].toUpperCase();
            n = dr = ref.length;
        } else if (m[6]) {
            type = 'skip';
            dr = Number(m[7]);
            n = 1;
        } else {
            type = 'unknown';
            n = dr = dq = Number(m[9]);
        }
        if (!Number.isSafeInteger(n) || n < 1 || !Number.isSafeInteger(dr) || dr < 0)
            throw Error('Invalid cs length');
        counts[type] += type === 'skip' ? dr : n;
        ops.push({ type, ref, query, n, r, q, dr, dq });
        r += dr;
        q += dir * dq;
    }
    if (r !== a.te + 1 || q !== (dir === 1 ? a.qe + 1 : a.qs))
        throw Error('cs lengths disagree with PAF coordinates; nucleotide display withheld.');
    return { ops, counts, total: ops.reduce((s, o) => s + o.n, 0), dir };
}
function cellsWindow(p, start, size) {
    let cells = [],
        pos = 0;
    for (const o of p.ops) {
        const end = pos + o.n;
        if (end <= start) {
            pos = end;
            continue;
        }
        if (pos >= start + size) break;
        for (let j = Math.max(0, start - pos); j < Math.min(o.n, start + size - pos); j++) {
            let r = o.dr ? o.r + j : null,
                q = o.dq ? o.q + p.dir * j : null;
            cells.push({
                type: o.type,
                r,
                q,
                ref:
                    o.type === 'skip' ? `~${o.dr}` : o.type === 'unknown' ? '?' : (o.ref[j] ?? '-'),
                query: o.type === 'skip' ? '…' : o.type === 'unknown' ? '?' : (o.query[j] ?? '-'),
                skip: o.type === 'skip' ? o.dr : 0,
            });
        }
        pos = end;
    }
    return cells;
}
function load(text, name) {
    const p = parsePAF(text);
    if (!p.rows.length)
        throw Error(
            `No usable PAF alignments with cs:Z: tags (${p.invalid} invalid, ${p.missing} without cs).`,
        );
    records = p.rows;
    groups = new Map();
    for (const a of records) {
        if (!groups.has(a.ref)) groups.set(a.ref, []);
        groups.get(a.ref).push(a);
    }
    $('refs').replaceChildren(
        ...[...groups]
            .sort((a, b) => b[1].length - a[1].length)
            .map(([r, v]) => option(r, `${r} · ${v.length} alignments`)),
    );
    $('provenance').textContent = /orf|cds|_all/i.test(name)
        ? 'Source: newly generated coding-sequence alignments (ORFs), not the original full-contig AGaVE2 mapping. No prediction section is shown.'
        : 'Source: ' +
          name +
          '. Query identity is taken from this PAF; verify whether it was generated from complete contigs or extracted coding sequences.';
    status(
        `Loaded ${name}: ${fmt(records.length)} alignment records; ${p.invalid} invalid and ${p.missing} without cs omitted.`,
    );
    $('mapping').hidden = false;
    selected = null;
    renderTracks();
}
function clearView() {
    $('mapping').hidden = true;
    $('detail').hidden = true;
    $('provenance').textContent = '';
    records = [];
    groups.clear();
    selected = null;
    parsed = null;
}
async function fetchFile(url, name) {
    const v = ++loadVersion;
    clearView();
    status('Loading ' + name + '…');
    try {
        const res = await fetch(url, { cache: 'no-store' });
        if (!res.ok) throw Error('HTTP ' + res.status);
        const t = await res.text();
        if (v === loadVersion) load(t, name);
    } catch (e) {
        if (v === loadVersion) {
            clearView();
            status(e.message, true);
        }
    }
}
async function discover() {
    try {
        const response = await fetch(RESULTS_DIR + 'index.json', { cache: 'no-store' });

        if (!response.ok) {
            throw Error(`HTTP ${response.status}: index.json`);
        }

        const names = await response.json();

        $('files').replaceChildren(
            option('', 'Choose a file'),
            ...names.map((name) => option(name, name)),
        );

        if (loadVersion) return;

        if (!names.length) {
            throw Error('No PAF files found.');
        }

        const name = names.find((n) => /_contig_aln\.paf$/i.test(n)) || names[0];

        $('files').value = name;

        await fetchFile(RESULTS_DIR + encodeURIComponent(name), name);
    } catch (e) {
        if (!loadVersion) {
            status('Automatic loading failed: ' + e.message, true);
        }
    }
}
function renderTracks() {
    const rows = (groups.get($('refs').value) || [])
        .filter(
            (a) => a.b >= Number($('minlen').value || 0) && a.mq >= Number($('minmapq').value || 0),
        )
        .sort((a, b) => a.ts - b.ts || a.te - b.te);
    const all = groups.get($('refs').value) || [];
    const tl = all[0]?.tl || 1;
    const valid = rows.filter((a) => a.tl === tl);
    $('stats').textContent =
        `${fmt(tl)} bp reference · ${fmt(valid.length)} / ${fmt(all.length)} alignment records · ${fmt(new Set(valid.map((a) => a.q)).size)} distinct query IDs`;
    const box = $('tracks');
    box.style.setProperty(
        '--track',
        `${Math.max(800, box.clientWidth - 270) * Number($('zoom').value)}px`,
    );
    box.replaceChildren();
    const axis = document.createElement('div');
    axis.className = 'trackrow axis';
    const label = document.createElement('div');
    label.className = 'tracklabel';
    label.textContent = 'Reference position (bp)';
    const plot = document.createElement('div');
    plot.className = 'trackplot';
    for (let j = 0; j <= 10; j++) {
        const t = document.createElement('span');
        t.className = 'tick';
        t.style.left = `${j * 10}%`;
        t.textContent = fmt(Math.max(1, Math.round((tl * j) / 10)));
        plot.append(t);
    }
    axis.append(label, plot);
    box.append(axis);
    const frag = document.createDocumentFragment();
    for (const a of valid) {
        const row = document.createElement('div');
        row.className = 'trackrow';
        const name = document.createElement('div');
        name.className = 'tracklabel';
        name.textContent = a.q;
        name.title = a.q;
        const track = document.createElement('div');
        track.className = 'trackplot';
        const bar = document.createElement('button');
        bar.className =
            'bar' +
            (a.strand === '-' ? ' reverse' : '') +
            (a.secondary ? ' secondary' : '') +
            (selected?.id === a.id ? ' active' : '');
        bar.style.left = `${(100 * a.ts) / tl}%`;
        bar.style.width = `${(100 * (a.te - a.ts)) / tl}%`;
        bar.title = `${a.q}: ${a.ts + 1}–${a.te}, ${a.strand}, MAPQ ${a.mq}`;
        bar.setAttribute('aria-label', bar.title);
        bar.onclick = () => {
            box.querySelector('.active')?.classList.remove('active');
            bar.classList.add('active');
            select(a);
            $('detail').scrollIntoView({ block: 'nearest', behavior: 'smooth' });
        };
        track.append(bar);
        row.append(name, track);
        frag.append(row);
    }
    box.append(frag);
    if (!valid.length) {
        $('detail').hidden = true;
        selected = null;
        return;
    }
    if (!valid.some((a) => a.id === selected?.id)) {
        select(valid[0]);
        box.querySelector('.bar')?.classList.add('active');
    }
}
function select(a) {
    selected = a;
    offset = 0;
    $('detail').hidden = false;
    $('selection').textContent = `${a.q} → ${a.ref}`;
    $('details').textContent =
        `Reference ${fmt(a.ts + 1)}–${fmt(a.te)} / ${fmt(a.tl)} bp · Query ${fmt(a.qs + 1)}–${fmt(a.qe)} / ${fmt(a.ql)} nt · Strand ${a.strand} · MAPQ ${a.mq === 255 ? 'unavailable' : a.mq} · PAF identity ${((100 * a.m) / a.b).toFixed(2)}%`;
    try {
        parsed = decode(a);
        const c = parsed.counts;
        $('counts').textContent =
            `${fmt(c.match)} known matching bases · ${fmt(c.mismatch)} substitutions · ${fmt(c.insertion)} inserted bases · ${fmt(c.deletion)} deleted bases · ${fmt(c.skip)} skipped reference bases · ${fmt(c.unknown)} bases without letters (short cs)`;
        $('jump').max = parsed.total;
        renderBases();
    } catch (e) {
        parsed = null;
        $('counts').textContent = e.message;
        $('bases').replaceChildren();
        $('range').textContent = '';
        $('prev').disabled = $('next').disabled = true;
    }
}
function renderBases() {
    if (!parsed) return;
    const size = Number($('size').value);
    offset = Math.max(0, Math.min(offset, parsed.total - 1));
    const cells = cellsWindow(parsed, offset, size),
        box = $('bases');
    box.replaceChildren();
    for (const [label, kind] of [
        ['Reference bp', 'coord'],
        ['Reference', 'ref'],
        ['Correspondence', 'relation'],
        ['Query', 'query'],
        ['Query nt', 'qcoord'],
    ]) {
        const row = document.createElement('div');
        row.className = 'baserow';
        const l = document.createElement('div');
        l.className = 'baselabel';
        l.textContent = label;
        row.append(l);
        cells.forEach((c, i) => {
            let d = document.createElement('div');
            d.className = 'cell' + (c.skip ? ' wide' : '');
            if (kind === 'coord' || kind === 'qcoord') {
                d.classList.add('coord');
                const n = kind === 'coord' ? c.r : c.q;
                if (n !== null && (i === 0 || n % 10 === 0 || c.skip)) {
                    const sp = document.createElement('span');
                    sp.textContent = n;
                    d.append(sp);
                }
            } else if (kind === 'relation') {
                d.classList.add('relation', c.type === 'unknown' ? 'skip' : c.type);
                d.textContent = {
                    match: '|',
                    mismatch: '×',
                    insertion: '+',
                    deletion: '−',
                    skip: '~',
                    unknown: '?',
                }[c.type];
            } else {
                d.classList.add(c.type === 'unknown' ? 'skip' : c.type);
                d.textContent = c[kind];
            }
            d.title = `${c.type}; reference ${c.r ?? 'gap'}${c.skip ? '–' + (c.r + c.skip - 1) : ''}; query ${c.q ?? 'gap'}`;
            row.append(d);
        });
        box.append(row);
    }
    box.scrollLeft = 0;
    $('range').textContent =
        `${fmt(offset + 1)}–${fmt(offset + cells.length)} of ${fmt(parsed.total)} columns/tokens`;
    $('jump').value = offset + 1;
    $('prev').disabled = offset === 0;
    $('next').disabled = offset + size >= parsed.total;
}
$('files').onchange = () => {
    const name = $('files').value;

    if (name) {
        fetchFile(RESULTS_DIR + encodeURIComponent(name), name);
    }
};

$('file').onchange = async () => {
    const file = $('file').files[0];
    if (!file) return;

    const version = ++loadVersion;
    clearView();

    try {
        const text = await file.text();

        if (version === loadVersion) {
            load(text, file.name);
        }
    } catch (e) {
        if (version === loadVersion) {
            status(e.message, true);
        }
    }
};

$('refs').onchange = renderTracks;
$('minlen').oninput = renderTracks;
$('minmapq').oninput = renderTracks;
$('zoom').onchange = renderTracks;

$('size').onchange = renderBases;

$('prev').onclick = () => {
    offset -= Number($('size').value);
    renderBases();
};

$('next').onclick = () => {
    offset += Number($('size').value);
    renderBases();
};

$('jump').onchange = () => {
    offset = Number($('jump').value) - 1;
    renderBases();
};

discover();
