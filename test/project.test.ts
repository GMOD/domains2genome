import { mkdtempSync, writeFileSync } from 'node:fs'
import { tmpdir } from 'node:os'
import path from 'node:path'

import { expect, test } from 'vitest'

import {
  bestOfOverlappingHmmerHits,
  evalueScore,
  findTranscript,
  parseCall,
  placeProteinFeatures,
  projectResidues,
  readCodingTranscripts,
  readLines,
} from '../src/index.ts'
import { gff3 } from './fixtures.ts'

function tmpFile(name: string, text: string) {
  const file = path.join(mkdtempSync(path.join(tmpdir(), 'ips2g-')), name)
  writeFileSync(file, text)
  return file
}

test('reads CDS parts and matches a protein by any of its names', async () => {
  const { lookup, transcripts } = await readCodingTranscripts(
    tmpFile('genes.gff3', gff3),
  )
  expect(transcripts).toBe(3)
  const ncbi = findTranscript(lookup, 'XP_1.1')!
  expect(ncbi.id).toBe('rna-XM_1.1')
  expect(ncbi.name).toBe('XM_1.1')
  expect(findTranscript(lookup, 'minus')!.name).toBe('minus')
  // residues 8..14 are CDS bases 21..42: 9 in the first part, 12 in the second
  expect(projectResidues(ncbi, 8, 14)).toEqual([
    { start: 121, end: 130 },
    { start: 200, end: 212 },
  ])
  expect(findTranscript(lookup, 'XM_1')).toBe(ncbi)
  // a minus-strand CDS translates from its rightmost part
  expect(projectResidues(findTranscript(lookup, 'minus')!, 1, 12)).toEqual([
    { start: 324, end: 330 },
    { start: 400, end: 430 },
  ])
  // the leading phase base belongs to no residue
  expect(projectResidues(findTranscript(lookup, 'partial')!, 1, 1)).toEqual([
    { start: 11, end: 14 },
  ])
  expect(findTranscript(lookup, 'XP_2')).toBeUndefined()
})

test('a Name two transcripts share falls back to their IDs', async () => {
  const { lookup } = await readCodingTranscripts(
    tmpFile(
      'genes.gff3',
      [
        'ctgA\t.\tmRNA\t1\t30\t.\t+\t.\tID=t1;Name=GENE',
        'ctgA\t.\tmRNA\t1\t30\t.\t+\t.\tID=t2;Name=GENE',
        'ctgA\t.\tCDS\t1\t30\t.\t+\t0\tParent=t1',
        'ctgA\t.\tCDS\t1\t30\t.\t+\t0\tParent=t2',
        '',
      ].join('\n'),
    ),
  )
  expect(findTranscript(lookup, 't1')!.name).toBe('t1')
  expect(findTranscript(lookup, 't2')!.name).toBe('t2')
})

test("a Name equal to another transcript's ID falls back to the ID", async () => {
  const { lookup } = await readCodingTranscripts(
    tmpFile(
      'genes.gff3',
      [
        'ctgA\t.\tmRNA\t1\t30\t.\t+\t.\tID=A;Name=B',
        'ctgA\t.\tCDS\t1\t30\t.\t+\t0\tParent=A',
        'ctgA\t.\tCDS\t1\t30\t.\t+\t0\tParent=B',
        '',
      ].join('\n'),
    ),
  )
  expect(findTranscript(lookup, 'A')!.name).toBe('A')
  expect(findTranscript(lookup, 'B')!.name).toBe('B')
})

test('a bare % in an attribute stays as written', async () => {
  const { lookup } = await readCodingTranscripts(
    tmpFile(
      'genes.gff3',
      [
        'ctgA\t.\tgene\t1\t30\t.\t+\t.\tID=g;Note=50% identity',
        'ctgA\t.\tmRNA\t1\t30\t.\t+\t.\tID=t;Parent=g;Name=T%2C1',
        'ctgA\t.\tCDS\t1\t30\t.\t+\t0\tParent=t',
        '',
      ].join('\n'),
    ),
  )
  expect(findTranscript(lookup, 't')!.name).toBe('T,1')
})

test('reads tags in any case, as a gene track does', async () => {
  const { lookup } = await readCodingTranscripts(
    tmpFile(
      'genes.gff3',
      [
        'ctgA\t.\tmRNA\t1\t30\t.\t-\t.\tid=t;name=T1',
        'ctgA\t.\tCDS\t1\t30\t.\t-\t0\tparent=t;protein_id=P1',
        '',
      ].join('\n'),
    ),
  )
  const transcript = findTranscript(lookup, 'P1')!
  expect(transcript.name).toBe('T1')
  expect(transcript.strand).toBe(-1)
  expect(transcript.subfeatures).toEqual([
    { refName: 'ctgA', start: 0, end: 30, type: 'CDS', phase: 0 },
  ])
})

test('reads a GTF', async () => {
  const { lookup } = await readCodingTranscripts(
    tmpFile(
      'genes.gtf',
      'chr1\t.\tCDS\t11\t40\t.\t+\t0\tgene_id "g"; transcript_id "T1"; protein_id "P1";\n',
    ),
  )
  expect(findTranscript(lookup, 'P1')!.id).toBe('T1')
})

const genesOf = async (text: string) =>
  Object.fromEntries(
    (
      await readCodingTranscripts(tmpFile('genes.gff3', text))
    ).codingTranscripts.map(t => [t.id, t.gene]),
  )

test("a transcript's gene is its parent gene's Name, else its own gene tag, else the gene's ID", async () => {
  const genes = await genesOf(
    [
      // NCBI: the mRNA names the gene too, and the gene row comes first
      'c\t.\tgene\t1\t90\t.\t+\t.\tID=gene-Su(var)3-9;Name=Su(var)3-9;gene=Su(var)3-9',
      'c\t.\tmRNA\t1\t90\t.\t+\t.\tID=rna-X1;Parent=gene-Su(var)3-9;gene=Su(var)3-9',
      'c\t.\tCDS\t1\t90\t.\t+\t0\tParent=rna-X1',
      // Ensembl: only the gene row has a Name, and it comes after the CDS
      'c\t.\tmRNA\t101\t190\t.\t+\t.\tID=transcript:T2;Parent=gene:G2',
      'c\t.\tCDS\t101\t190\t.\t+\t0\tParent=transcript:T2',
      'c\t.\tgene\t101\t190\t.\t+\t.\tID=gene:G2;Name=BRCA2',
      // no gene row at all
      'c\t.\tmRNA\t201\t290\t.\t+\t.\tID=t3;Parent=g3',
      'c\t.\tCDS\t201\t290\t.\t+\t0\tParent=t3',
      // a prokaryote's CDS whose parent is the gene itself
      'c\t.\tgene\t301\t390\t.\t+\t.\tID=gene-b0001;Name=thrL;gene=thrL',
      'c\t.\tCDS\t301\t390\t.\t+\t0\tParent=gene-b0001',
      // a CDS whose parent has no row
      'c\t.\tCDS\t401\t490\t.\t+\t0\tParent=orphan',
    ].join('\n'),
  )
  expect(genes).toEqual({
    'rna-X1': 'Su(var)3-9',
    'transcript:T2': 'BRCA2',
    t3: 'g3',
    'gene-b0001': 'thrL',
    orphan: '-',
  })
})

test("a GTF transcript's gene is its gene_name, else its gene_id", async () => {
  const genes = await genesOf(
    [
      'c\t.\tCDS\t1\t90\t.\t+\t0\tgene_id "ENSG1"; transcript_id "T1"; gene_name "BRCA2";',
      'c\t.\tCDS\t101\t190\t.\t+\t0\tgene_id "ENSG2"; transcript_id "T2";',
    ].join('\n'),
  )
  expect(genes).toEqual({ T1: 'BRCA2', T2: 'ENSG2' })
})

const hmmscanRow =
  'Pkinase PF00069.29 264 XP_1.1 - 600 1e-50 170.2 0.1 1 1 1e-53 2e-50 169.9 0.1 1 264 4 9 3 10 0.95 Protein kinase domain'
const hmmsearchRow =
  'XP_1.1 - 600 Pkinase PF00069.29 264 1e-50 170.2 0.1 1 1 1e-53 2e-50 169.9 0.1 1 264 4 9 3 10 0.95 serine/threonine kinase [Homo sapiens]'

test('a HMMER row names the protein on whichever side it sits, and hmmsearch gives no HMM description', () => {
  const isProtein = (id: string) => id === 'XP_1.1'
  const expected = {
    protein: 'XP_1.1',
    start: 4,
    end: 9,
    accession: 'PF00069.29',
    name: 'Pkinase',
    description: 'Protein kinase domain',
    source: 'HMMER',
    evalue: '2e-50',
  }
  expect(parseCall(hmmscanRow, isProtein)).toEqual(expected)
  expect(parseCall(hmmsearchRow, isProtein)).toEqual({
    ...expected,
    description: '-',
  })
  expect(parseCall('# comment', isProtein)).toBeUndefined()
})

// rows from interproscan6's own tests/data/output (Apache-2.0)
test('reads an InterProScan TSV row', () => {
  const pfam =
    'sp|Q9QXX0|JAG1_MOUSE\t0001C5D32DCCB8E03267C370872E1694\t1218\tPfam\tPF07657\tN terminus of Notch ligand C2-like domain\t32\t185\t9.0E-55\tPfam\t12-04-2026\tIPR011651\tNotch ligand, N-terminal domain\t-\t-'
  expect(parseCall(pfam, () => false)).toEqual({
    protein: 'sp|Q9QXX0|JAG1_MOUSE',
    start: 32,
    end: 185,
    accession: 'PF07657',
    name: 'N terminus of Notch ligand C2-like domain',
    description: 'Notch ligand, N-terminal domain',
    source: 'Pfam',
    evalue: '9.0E-55',
  })
})

test('reads an InterProScan 6 GFF3 row, its short name the name', () => {
  const row =
    'sp|Q9QXX0|JAG1_MOUSE\tPfam\tpolypeptide_domain\t32\t185\t9.0E-55\t.\t.\tName=MNNL;Alias=PF07657;Dbxref=InterPro:IPR011651;type=Domain;representative=false'
  expect(parseCall(row, () => false)).toEqual({
    protein: 'sp|Q9QXX0|JAG1_MOUSE',
    start: 32,
    end: 185,
    accession: 'PF07657',
    name: 'MNNL',
    description: '',
    source: 'Pfam',
    evalue: '9.0E-55',
  })
})

test('reads an InterProScan 5 GFF3 row and skips the protein itself', () => {
  const row =
    'P51587\tPfam\tprotein_match\t1002\t1036\t1.1E-6\t+\t.\tTarget=P51587 1002 1036;ID=match$1_1002_1036;signature_desc=BRCA2 repeat;Name=PF00634;status=T'
  expect(parseCall(row, () => false)).toMatchObject({
    protein: 'P51587',
    accession: 'PF00634',
    name: 'BRCA2 repeat',
    evalue: '1.1E-6',
  })
  expect(
    parseCall(
      'P51587\t.\tpolypeptide\t1\t3418\t.\t+\t.\tID=P51587',
      () => false,
    ),
  ).toBeUndefined()
})

// InterProScan scores PANTHER differently in its two formats, so E-values are
// compared on the Pfam rows alone
test("InterProScan's TSV and GFF3 of one run give the same calls", async () => {
  const keys = async (file: string) => {
    const found: string[] = []
    for await (const line of readLines(file)) {
      const c = parseCall(line, () => false)
      if (c) {
        const evalue = c.source === 'Pfam' ? c.evalue : ''
        found.push(
          [c.protein, c.source, c.accession, c.start, c.end, evalue].join(' '),
        )
      }
    }
    return found.sort()
  }
  const data = path.join(import.meta.dirname, 'data')
  const tsv = await keys(path.join(data, 'jag1.tsv'))
  expect(tsv).toHaveLength(169)
  expect(await keys(path.join(data, 'jag1.gff3'))).toEqual(tsv)
})

const hit = (name: string, start: number, end: number, evalue: string) => ({
  protein: 'p',
  start,
  end,
  accession: name,
  name,
  description: '',
  source: 'HMMER',
  evalue,
})

test('the best of overlapping HMMER hits wins; InterProScan calls pass through', () => {
  const kept = bestOfOverlappingHmmerHits([
    hit('SH3_1', 10, 60, '1e-10'),
    hit('SH3_2', 12, 62, '1e-12'),
    hit('SH2', 58, 150, '1e-5'),
    { ...hit('PF1', 10, 60, '1'), source: 'Pfam' },
  ])
  expect(kept.map(k => k.name).sort()).toEqual(['PF1', 'SH2', 'SH3_2'])
})

// XP_006561370.1, a honey bee fusion of two proteins: the envelopes overlap by
// most of SET, the alignments by less than half
test('hits whose envelopes overlap but whose alignments barely do are both kept', () => {
  const rows = [
    'GTP_EFTU PF00009.34 188 XP_006561370.1 - 949 2.7e-27 96.1 0 1 1 4.8e-24 4.0e-20 72.7 0 43 187 546 734 522 735 0.9 Elongation factor Tu GTP binding domain',
    'SET PF00856.35 105 XP_006561370.1 - 949 7.3e-07 30.1 0 1 1 8.7e-11 7.3e-07 30.1 0 1 62 507 577 507 612 0.9 SET domain',
  ]
  const kept = bestOfOverlappingHmmerHits(
    rows.map(row => parseCall(row, id => id === 'XP_006561370.1')!),
  )
  expect(kept.map(k => [k.name, k.start, k.end])).toEqual([
    ['GTP_EFTU', 546, 734],
    ['SET', 507, 577],
  ])
})

// XP_623071.1: IMPDH's alignment runs over the two CBS domains inserted in it
test('a domain Pfam lists as nested in the one around it is kept', () => {
  const impdh = { ...hit('IMPDH', 32, 513, '1e-139'), accession: 'PF00478.31' }
  const cbs = { ...hit('CBS', 119, 166, '5e-7'), accession: 'PF00571.35' }
  const names = (calls: Parameters<typeof bestOfOverlappingHmmerHits>[0]) =>
    bestOfOverlappingHmmerHits(calls).map(k => k.name)
  expect(names([impdh, cbs])).toEqual(['IMPDH', 'CBS'])
  // the outer domain is as safe when the nested one scores better
  expect(names([{ ...impdh, evalue: '1' }, cbs])).toEqual(['CBS', 'IMPDH'])
  // an unlisted family inside IMPDH, and a listed one that only straddles it
  expect(names([impdh, { ...cbs, accession: 'PF03060.21' }])).toEqual(['IMPDH'])
  expect(names([impdh, { ...cbs, start: 480, end: 530 }])).toEqual(['IMPDH'])
})

test('overlapping HMMER hits tied on E-value keep the same winner in any order', () => {
  const tied = [hit('SH3_2', 12, 62, '1e-10'), hit('SH3_1', 10, 60, '1e-10')]
  expect(bestOfOverlappingHmmerHits(tied).map(k => k.name)).toEqual(['SH3_1'])
  expect(
    bestOfOverlappingHmmerHits(tied.toReversed()).map(k => k.name),
  ).toEqual(['SH3_1'])
})

test('the BED score is ten times -log10(E), within 0..1000', () => {
  expect(evalueScore('1e-50')).toBe(500)
  expect(evalueScore('0')).toBe(1000)
  expect(evalueScore('2')).toBe(0)
  expect(evalueScore('-')).toBe(0)
})

test('an ID as written beats another ID with its version dropped', async () => {
  const { lookup } = await readCodingTranscripts(
    tmpFile(
      'genes.gff3',
      [
        'c\t.\tCDS\t1\t30\t.\t+\t0\tParent=foo',
        'c\t.\tCDS\t101\t130\t.\t+\t0\tParent=foo.1',
        'c\t.\tCDS\t201\t230\t.\t+\t0\tParent=AT1G01010.1',
        'c\t.\tCDS\t301\t330\t.\t+\t0\tParent=AT1G01010.2',
      ].join('\n'),
    ),
  )
  expect(findTranscript(lookup, 'foo')!.id).toBe('foo')
  expect(findTranscript(lookup, 'foo.1')!.id).toBe('foo.1')
  expect(findTranscript(lookup, 'AT1G01010.2')!.id).toBe('AT1G01010.2')
  expect(findTranscript(lookup, 'AT1G01010')).toBeUndefined()
})

// Prokka writes a gene's CDS alone, and names the protein by its ID
test('a GFF3 CDS with no Parent is its own transcript', async () => {
  const { lookup } = await readCodingTranscripts(
    tmpFile(
      'genes.gff3',
      'ctgA\t.\tCDS\t1\t30\t.\t+\t0\tID=PROKKA_1;Name=dnaA;gene=dnaA\n',
    ),
  )
  const transcript = findTranscript(lookup, 'PROKKA_1')!
  expect(transcript).toMatchObject({ name: 'dnaA', gene: 'dnaA' })
  expect(projectResidues(transcript, 2, 3)).toEqual([{ start: 3, end: 9 }])
})

const place = async (genes: string, proteins: string[], gff3Out = false) =>
  placeProteinFeatures(
    tmpFile(genes.includes('gene_id "') ? 'genes.gtf' : 'genes.gff3', genes),
    tmpFile(
      'calls.tsv',
      proteins
        .map(p => `${p}\tm\t20\tPfam\tPF1\tdom\t1\t5\t1E-5\tT\td`)
        .join('\n'),
    ),
    { gff3: gff3Out },
  )

test('a transcript ID on two contigs is a transcript on each', async () => {
  const row = (contig: string, type: string, start: number) =>
    `${contig}\t.\t${type}\t${start}\t${start + 29}\t.\t+\t0\tgene_id "g"; transcript_id "t";`
  const gtf = [
    row('chrX', 'exon', 101),
    row('chrX', 'CDS', 101),
    row('chrY', 'exon', 9001),
    row('chrY', 'CDS', 9001),
    '',
  ].join('\n')
  const bed = await place(gtf, ['t'])
  expect(bed.lines.map(l => l.split('\t').slice(0, 3))).toEqual([
    ['chrX', '100', '115'],
    ['chrY', '9000', '9015'],
  ])
  expect(bed.lines.map(l => l.split('\t')[15])).toEqual(['t', 't'])

  const { lines } = await place(gtf, ['t'], true)
  const column9 = (type: string) =>
    lines.map(l => l.split('\t')).filter(c => c[2] === type)
  expect(column9('mRNA').map(c => c[8])).toEqual([
    'ID=t;Name=t;gene=g',
    'ID=t_chrY;Name=t;gene=g',
  ])
  expect(column9('exon').map(c => [c[0], c[8]])).toEqual([
    ['chrX', 'Parent=t'],
    ['chrY', 'Parent=t_chrY'],
  ])
  expect(column9('protein_match').map(c => c[8]!.split(';')[1])).toEqual([
    'Parent=t',
    'Parent=t_chrY',
  ])
})

// NCBI gives identical prokaryote proteins one WP_ accession
test('a protein_id on several loci puts its domains on each', async () => {
  const gff = [
    'c\t.\tCDS\t1\t30\t.\t+\t0\tID=a;Parent=gene-a;protein_id=WP_1.1',
    'c\t.\tCDS\t101\t130\t.\t+\t0\tID=b;Parent=gene-b;protein_id=WP_1.1',
    '',
  ].join('\n')
  for (const name of ['WP_1.1', 'WP_1']) {
    const { lines } = await place(gff, [name])
    expect(lines.map(l => l.split('\t')[15])).toEqual(['gene-a', 'gene-b'])
  }
})

test('a version dropped from two different names matches neither', async () => {
  const { loci } = await readCodingTranscripts(
    tmpFile(
      'genes.gff3',
      'c\t.\tCDS\t1\t30\t.\t+\t0\tParent=A.1\nc\t.\tCDS\t1\t30\t.\t+\t0\tParent=A.2\n',
    ),
  )
  expect(findTranscript(loci, 'A')).toBeUndefined()
})

const EXPECTED = [
  'ctgA\t.\tmRNA\t101\t230\t.\t+\t.\tID=rna-XM_1.1;Name=XM_1.1;protein_id=XP_1.1',
  'ctgA\t.\tCDS\t101\t130\t.\t+\t0\tParent=rna-XM_1.1',
  'ctgA\tPfam\tprotein_match\t101\t115\t1E-5\t+\t.\tID=rna-XM_1.1:PF1:1-5;Parent=rna-XM_1.1;Name=dom;accession=PF1;description=dom;proteinStart=1;proteinEnd=5',
  'ctgA\t.\tCDS\t201\t230\t.\t+\t0\tParent=rna-XM_1.1',
  'ctgA\t.\tmRNA\t301\t430\t.\t-\t.\tID=minus;Name=minus',
  'ctgA\t.\tCDS\t301\t330\t.\t-\t0\tParent=minus',
  'ctgA\t.\tCDS\t401\t430\t.\t-\t0\tParent=minus',
  'ctgB\t.\tmRNA\t11\t40\t.\t+\t.\tID=partial;Name=partial',
  'ctgB\t.\tCDS\t11\t40\t.\t+\t1\tParent=partial',
]

test('a file with one locus per ID is written as before', async () => {
  const { lines } = await place(gff3, ['XP_1.1'], true)
  expect(lines).toEqual(EXPECTED)
})
