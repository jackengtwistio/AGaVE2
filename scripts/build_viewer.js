#!/usr/bin/env node
// Generate a self-contained AGaVE2 report, or serve an existing report locally.
const fs = require('node:fs');
const path = require('node:path');

function parseFasta(text) {
    const records = new Map();
    let id;
    for (const raw of text.split(/\r?\n/)) {
        const line = raw.trim();
        if (!line) continue;
        if (line.startsWith('>')) {
            id = line.slice(1).trim().split(/\s+/)[0];
            if (!id || records.has(id)) throw Error('Invalid or duplicate FASTA ID: ' + id);
            records.set(id, '');
        } else {
            if (!id) throw Error('Missing FASTA header');
            records.set(id, records.get(id) + line.replace(/\s/g, ''));
        }
    }
    return records;
}

function parseAlignments(text) {
    const hits = new Map();
    for (const line of text.split(/\r?\n/)) {
        if (!line.trim()) continue;
        // The headerless AGaVE2 CSV starts with viral reference, contig ID.
        const m = line.match(/^(?:"((?:[^"]|"")*)"|([^,]*)),(?:"((?:[^"]|"")*)"|([^,]*))(?:,|$)/);
        if (!m) throw Error('Invalid alignment CSV row: ' + line);
        const ref = (m[1] ?? m[2]).replace(/""/g, '"').trim();
        const id = (m[3] ?? m[4]).replace(/""/g, '"').trim();
        if (ref === '0' && id === '0') continue; // no-hit sentinel
        if (!id || !ref) throw Error('Missing contig or reference ID');
        if (!hits.has(id)) hits.set(id, new Set());
        hits.get(id).add(ref);
    }
    return hits;
}

function generate(fasta, csv, template, css, js, output, sample) {
    const sequences = parseFasta(fs.readFileSync(fasta, 'utf8'));
    const hits = parseAlignments(fs.readFileSync(csv, 'utf8'));
    const records = [], missing = [];
    for (const [id, refs] of hits) {
        if (sequences.has(id)) records.push({ id, seq: sequences.get(id), refs: [...refs] });
        else missing.push(id);
    }
    const data = JSON.stringify({ records, missing, sample }).replace(/</g, '\u003c');
    const html = fs.readFileSync(template, 'utf8')
        .replace('<link rel="stylesheet" href="style.css">', () => '<style>' + fs.readFileSync(css, 'utf8') + '</style>')
        .replace('<script id="data" type="application/json">{"records":[],"missing":[]}</script>', () => '<script id="data" type="application/json">' + data + '</script>')
        .replace('<script src="visualizer.js"></script>', () => '<script>' + fs.readFileSync(js, 'utf8') + '</script>');
    fs.mkdirSync(path.dirname(output), { recursive: true });
    fs.writeFileSync(output, html);
    console.log('Report: ' + output + ' (' + records.length + ' mapped contigs)');
    if (missing.length) console.warn('Warning: ' + missing.length + ' unmatched alignment IDs');
}
const args = process.argv.slice(2);
if (args.length !== 7) throw Error('Usage: node build_viewer.js FASTA CSV HTML CSS JS OUTPUT SAMPLE');
generate(...args);
