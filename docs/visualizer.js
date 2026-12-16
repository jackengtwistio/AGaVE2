const $ = id => document.getElementById(id);
const { records, missing, sample } = JSON.parse($('data').textContent);
if (sample !== undefined) {
    $('status').textContent = sample + ': ' + records.length + ' mapped contig(s).' +
        (missing.length ? ' Warning: ' + missing.length + ' unmatched contig IDs.' : '');
}
for (const [i, r] of records.entries()) {
    const option = document.createElement('option');
    option.value = i;
    option.textContent = r.id + ' (' + r.seq.length + ' nt)';
    $('contig').append(option);
}
function showSequence() {
    const r = records[Number($('contig').value)];
    if (!r) return;
    $('info').textContent = r.seq.length + ' nt | Viral references: ' + r.refs.join(', ');
    const seq = $('rna').checked ? r.seq.replace(/T/g, 'U').replace(/t/g, 'u') : r.seq;
    $('sequence').textContent = (seq.match(/.{1,80}/g) || []).join('\n');
}
$('contig').onchange = $('rna').onchange = showSequence;
$('viewer').hidden = !records.length;
if (records.length) showSequence();
