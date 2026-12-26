import { createReadStream } from 'node:fs'
import { createInterface } from 'node:readline'
import { createGunzip } from 'node:zlib'

import { getAttribute, parseFeatureLazy } from '@gmod/gff-nostream'
import { proteinRangeToGenome } from 'g2p_mapper'

import { NESTED_PAIRS } from './nested.generated.ts'

import type { Readable } from 'node:stream'
import type { Feat } from 'g2p_mapper'

export interface CodingTranscript extends Feat {
  id: string
  /** JBrowse's default label for the transcript, its `Name` else its ID, or its ID where another transcript writes that Name */
  name: string
  strand: 1 | -1
  /** the CDS segments */
  subfeatures: Feat[]
  /** the exons, where the annotation writes them */
  exons: { start: number; end: number }[]
  /** the CDS's `protein_id`, or `-` */
  protein: string
  /** the CDS's `product`, or `-` */
  product: string
  /** the gene's label: its GFF3 `Name`, else the transcript's `gene`, else the gene's ID; from a GTF its `gene_name`, else its `gene_id`; or `-` */
  gene: string
}

export interface ProteinCall {
  protein: string
  start: number
  end: number
  accession: string
  name: string
  description: string
  source: string
  evalue: string
}

export async function* readLines(file: string) {
  const raw = createReadStream(file)
  let input: Readable = raw
  if (/\.b?gz$/i.test(file)) {
    const gunzip = createGunzip()
    raw.on('error', (e: Error) => gunzip.destroy(e))
    input = raw.pipe(gunzip)
  }
  yield* createInterface({ input, crlfDelay: Infinity })
}

interface AnnotationRow {
  type: string | null
  refName: string
  start: number
  end: number
  strand: 1 | -1
  phase: number
  attribute: (key: string) => string[]
}

const asList = (v: string | string[] | undefined) =>
  v === undefined ? [] : Array.isArray(v) ? v : [v]

// gff-nostream is the parser JBrowse reads the gene track with, so a tag's
// case, escapes and multiple values come out as the gene track's labels do
function parseGff3Row(line: string): AnnotationRow {
  const feature = parseFeatureLazy(line)
  return {
    type: feature.type,
    refName: feature.refName,
    start: feature.start,
    end: feature.end,
    strand: feature.strand === -1 ? -1 : 1,
    phase: feature.phase ?? 0,
    attribute: key => asList(getAttribute(feature, key)),
  }
}

function gtfRow(cols: string[]): AnnotationRow {
  const attrs = new Map<string, string>()
  for (const m of cols[8]!.matchAll(/(\S+)\s+"([^"]*)"/g)) {
    attrs.set(m[1]!.toLowerCase(), m[2]!)
  }
  return {
    type: cols[2]!,
    refName: cols[0]!,
    start: +cols[3]! - 1,
    end: +cols[4]!,
    strand: cols[6] === '-' ? -1 : 1,
    phase: cols[7] === '.' ? 0 : +cols[7]!,
    attribute: key => asList(attrs.get(key)),
  }
}

interface Gff3Feature {
  name?: string
  gene?: string
  parent?: string
}

// an ID names one feature per contig
const onContig = (refName: string, id: string) => `${refName}\t${id}`

function geneLabel(
  features: Map<string, Gff3Feature>,
  refName: string,
  id: string,
) {
  const feature = features.get(onContig(refName, id))
  const parent = feature?.parent
  const parentName =
    parent === undefined
      ? undefined
      : features.get(onContig(refName, parent))?.name
  return parentName ?? feature?.gene ?? parent
}

const withoutPrefix = (id: string) =>
  id.replace(/^(cds|rna|transcript|CDS)[-:]/, '')
const withoutVersion = (id: string) => id.replace(/\.\d+$/, '')

/**
 * Every spelling a protein FASTA might use for a transcript's product: the
 * transcript ID (gffread, funannotate, BRAKER), the CDS's `protein_id` (NCBI,
 * Ensembl) or its ID, each also without an Ensembl/NCBI `type:`/`type-`
 * prefix and without a `.N` version.
 */
function proteinKeys(ids: string[]) {
  return new Set(
    ids.flatMap(id => {
      const bare = withoutPrefix(id)
      return [id, bare, withoutVersion(id), withoutVersion(bare)]
    }),
  )
}

function addTo<T>(map: Map<string, Set<T>>, key: string, values: Iterable<T>) {
  const set = map.get(key) ?? new Set<T>()
  for (const value of values) {
    set.add(value)
  }
  map.set(key, set)
  return set
}

/**
 * The transcripts each protein name stands for. A name as written takes every
 * transcript that carries it. A form with its prefix or version dropped counts
 * where one written name accounts for all of them: AT1G01010 from .1 and .2 is
 * neither's.
 */
function lociByName(
  entries: { transcript: CodingTranscript; aliases: string[] }[],
  writtenIds: Map<CodingTranscript, string>,
) {
  const exact = new Map<string, Set<CodingTranscript>>()
  for (const { transcript, aliases } of entries) {
    for (const id of [writtenIds.get(transcript)!, ...aliases]) {
      addTo(exact, id, [transcript])
    }
  }
  const loose = new Map<string, Set<CodingTranscript>>()
  const widest = new Map<string, number>()
  for (const [id, transcripts] of exact) {
    for (const key of proteinKeys([id])) {
      addTo(loose, key, transcripts)
      widest.set(key, Math.max(widest.get(key) ?? 0, transcripts.size))
    }
  }
  const loci = new Map<string, CodingTranscript[]>()
  for (const [key, transcripts] of loose) {
    if (transcripts.size === widest.get(key)) {
      loci.set(key, [...transcripts])
    }
  }
  for (const [id, transcripts] of exact) {
    loci.set(id, [...transcripts])
  }
  return loci
}

/**
 * Reads the CDS rows of a GFF3 or GTF into coding transcripts, one for each
 * contig an ID is on. `loci` maps every name their protein might go by to all
 * of them, and `lookup` to the first.
 */
export async function readCodingTranscripts(file: string) {
  const byTranscript = new Map<
    string,
    { transcript: CodingTranscript; aliases: string[] }
  >()
  const writtenIds = new Map<CodingTranscript, string>()
  const gff3Features = new Map<string, Gff3Feature>()
  const exonsByParent = new Map<string, { start: number; end: number }[]>()
  for await (const line of readLines(file)) {
    const cols = line.split('\t')
    if (line.startsWith('#') || cols.length < 9) {
      continue
    }
    const isGtf = /^\s*\w+\s+"/.test(cols[8]!)
    const row = isGtf ? gtfRow(cols) : parseGff3Row(line)
    if (row.type === 'exon') {
      for (const parent of row.attribute(isGtf ? 'transcript_id' : 'parent')) {
        const key = onContig(row.refName, parent)
        const exons = exonsByParent.get(key) ?? []
        exons.push({ start: row.start, end: row.end })
        exonsByParent.set(key, exons)
      }
      continue
    }
    if (row.type !== 'CDS') {
      const [id] = row.attribute('id')
      if (!isGtf && id) {
        const [name] = row.attribute('name')
        const [gene] = row.attribute('gene')
        const [parent] = row.attribute('parent')
        gff3Features.set(onContig(row.refName, id), { name, gene, parent })
      }
      continue
    }
    let parents = row.attribute(isGtf ? 'transcript_id' : 'parent')
    // a CDS with no Parent, as a prokaryote's annotation writes one, is the
    // transcript itself
    if (!isGtf && parents.length === 0) {
      const [id] = row.attribute('id')
      if (id) {
        const [name] = row.attribute('name')
        const [gene] = row.attribute('gene')
        gff3Features.set(onContig(row.refName, id), { name, gene })
        parents = [id]
      }
    }
    const [protein] = row.attribute('protein_id')
    const [product] = row.attribute('product')
    const [gtfGene] = isGtf
      ? [...row.attribute('gene_name'), ...row.attribute('gene_id')]
      : []
    const aliases = [
      ...row.attribute('protein_id'),
      ...(isGtf ? [] : row.attribute('id')),
    ]
    const cds = {
      refName: row.refName,
      start: row.start,
      end: row.end,
      type: 'CDS',
      phase: row.phase,
    }
    for (const parent of parents) {
      const key = onContig(row.refName, parent)
      const entry = byTranscript.get(key) ?? {
        transcript: {
          id: parent,
          name: parent,
          refName: cds.refName,
          start: cds.start,
          end: cds.end,
          strand: row.strand,
          subfeatures: [],
          exons: [],
          protein: '-',
          product: '-',
          gene: '-',
        },
        aliases: [],
      }
      byTranscript.set(key, entry)
      const { transcript } = entry
      writtenIds.set(transcript, parent)
      if (protein !== undefined) {
        transcript.protein = protein
      }
      if (product !== undefined) {
        transcript.product = product
      }
      if (gtfGene !== undefined) {
        transcript.gene = gtfGene
      }
      transcript.start = Math.min(transcript.start, cds.start)
      transcript.end = Math.max(transcript.end, cds.end)
      transcript.subfeatures.push(cds)
      entry.aliases.push(...aliases)
    }
  }
  for (const [key, exons] of exonsByParent) {
    const entry = byTranscript.get(key)
    if (entry) {
      entry.transcript.exons = exons.toSorted((a, b) => a.start - b.start)
    }
  }
  const entries = [...byTranscript.values()]
  const nameOf = ({ refName }: CodingTranscript, id: string) =>
    gff3Features.get(onContig(refName, id))?.name
  // a Name another transcript writes, as its Name or its ID, is not the
  // transcript's alone
  const nameWriters = new Map<string, Set<string>>()
  for (const { transcript } of entries) {
    const id = writtenIds.get(transcript)!
    for (const written of [id, nameOf(transcript, id) ?? id]) {
      addTo(nameWriters, written, [id])
    }
  }
  // output IDs are unique: a copy on a second contig takes the contig's name
  const taken = new Set(writtenIds.values())
  const seen = new Set<string>()
  for (const { transcript } of entries) {
    const id = writtenIds.get(transcript)!
    const name = nameOf(transcript, id)
    if (name && nameWriters.get(name)?.size === 1) {
      transcript.name = name
    }
    transcript.gene =
      geneLabel(gff3Features, transcript.refName, id) ?? transcript.gene
    if (seen.has(id)) {
      let unique = `${id}_${transcript.refName}`
      for (let n = 2; taken.has(unique); n++) {
        unique = `${id}_${transcript.refName}_${n}`
      }
      taken.add(unique)
      transcript.id = unique
    }
    seen.add(id)
  }
  const loci = lociByName(entries, writtenIds)
  return {
    lookup: new Map([...loci].map(([name, [first]]) => [name, first!])),
    loci,
    transcripts: entries.length,
    codingTranscripts: entries.map(e => e.transcript),
  }
}

/** What `lookup` or `loci` holds for a protein, under any spelling of its name */
export function findTranscript<T>(lookup: Map<string, T>, protein: string) {
  for (const key of proteinKeys([protein])) {
    const hit = lookup.get(key)
    if (hit) {
      return hit
    }
  }
  return undefined
}

/**
 * A feature row of InterProScan's GFF3. Version 6 writes the signature's short
 * name in `Name` and its accession in `Alias`; version 5 writes the accession
 * in `Name` and the description in `signature_desc`. A `polypeptide` row is
 * the protein itself.
 */
function interProGffCall(
  line: string,
  cols: string[],
): ProteinCall | undefined {
  const [protein, source, type, start, end, score] = cols
  if (type === 'polypeptide') {
    return undefined
  }
  const { attribute } = parseGff3Row(line)
  const [name = ''] = attribute('name')
  const [alias] = attribute('alias')
  const [description = ''] = attribute('signature_desc')
  return {
    protein: protein!,
    start: +start!,
    end: +end!,
    accession: alias ?? name,
    name: alias ? name : description || name,
    description,
    source: source!,
    evalue: score === '.' ? '-' : score!,
  }
}

/**
 * One line of InterProScan's TSV or GFF3, or of HMMER's `--domtblout` from
 * either hmmscan (query is the protein) or hmmsearch (target is the protein).
 * `isProtein` decides which side of a HMMER row names the protein.
 */
export function parseCall(
  line: string,
  isProtein: (id: string) => boolean,
): ProteinCall | undefined {
  if (line.startsWith('#') || line.trim() === '') {
    return undefined
  }
  const tabs = line.split('\t')
  if (tabs.length === 9) {
    return interProGffCall(line, tabs)
  }
  if (tabs.length >= 11) {
    const [protein, , , source, accession, description, start, end, evalue] =
      tabs
    return {
      protein: protein!,
      start: +start!,
      end: +end!,
      accession: accession!,
      name: description && description !== '-' ? description : accession!,
      description: tabs[12] && tabs[12] !== '-' ? tabs[12] : description!,
      source: source!,
      evalue: evalue!,
    }
  }
  const cols = line.trim().split(/\s+/)
  if (cols.length < 23) {
    return undefined
  }
  const hmmIsTarget = isProtein(cols[3]!) || !isProtein(cols[0]!)
  const [name, accession, protein] = hmmIsTarget
    ? [cols[0]!, cols[1]!, cols[3]!]
    : [cols[3]!, cols[4]!, cols[0]!]
  return {
    protein,
    // the alignment, as InterProScan reports; the envelope beside it can run
    // tens of residues past the match
    start: +cols[17]!,
    end: +cols[18]!,
    accession,
    name,
    // the description column is the target's, which from hmmsearch is the
    // protein's FASTA header rather than the HMM's
    description: hmmIsTarget ? cols.slice(22).join(' ') : '-',
    source: 'HMMER',
    evalue: cols[12]!,
  }
}

export const compareStrings = (a: string, b: string) =>
  a < b ? -1 : a > b ? 1 : 0

// HMMER prints E-values to two figures, so ties are common; breaking them
// on the hit itself keeps the winner independent of the input's order
const byEvalue = (a: ProteinCall, b: ProteinCall) =>
  +a.evalue - +b.evalue ||
  compareStrings(a.accession, b.accession) ||
  compareStrings(a.name, b.name) ||
  a.start - b.start ||
  a.end - b.end

const nestedPairs = new Set(NESTED_PAIRS)

const contains = (outer: ProteinCall, inner: ProteinCall) =>
  outer.start <= inner.start && outer.end >= inner.end

function isNestedPair(a: ProteinCall, b: ProteinCall) {
  const [x, y] = [withoutVersion(a.accession), withoutVersion(b.accession)]
  return (
    (contains(a, b) || contains(b, a)) &&
    (nestedPairs.has(`${x} ${y}`) || nestedPairs.has(`${y} ${x}`))
  )
}

/**
 * HMMER reports every family that clears its threshold, so related families
 * (SH3_1, SH3_2, SH3_9) stack on one stretch of protein. Where two hits on a
 * protein share more than half the shorter one, the lower E-value wins,
 * whatever their Pfam clans. Both stay where one lies inside the other and
 * Pfam lists the two families as nested, the exemption InterProScan makes.
 * Calls from InterProScan pass through, already resolved.
 */
export function bestOfOverlappingHmmerHits(calls: ProteinCall[]) {
  const kept: ProteinCall[] = []
  const byProtein = new Map<string, ProteinCall[]>()
  for (const call of calls) {
    if (call.source === 'HMMER') {
      const list = byProtein.get(call.protein) ?? []
      list.push(call)
      byProtein.set(call.protein, list)
    } else {
      kept.push(call)
    }
  }
  for (const hits of byProtein.values()) {
    const accepted: ProteinCall[] = []
    for (const hit of hits.sort(byEvalue)) {
      const clashes = accepted.some(a => {
        const shared =
          Math.min(a.end, hit.end) - Math.max(a.start, hit.start) + 1
        const shorter = Math.min(a.end - a.start, hit.end - hit.start) + 1
        return shared * 2 > shorter && !isNestedPair(a, hit)
      })
      if (!clashes) {
        accepted.push(hit)
      }
    }
    kept.push(...accepted)
  }
  return kept
}

/**
 * The genome blocks under residues `startAa..endAa` (1-based, inclusive, as
 * domain callers report them), in genome order. Callers run on gffread, NCBI
 * or Ensembl proteins, which start at the first complete codon.
 */
export function projectResidues(
  transcript: CodingTranscript,
  startAa: number,
  endAa: number,
) {
  return proteinRangeToGenome(transcript, startAa - 1, endAa, {
    partialCodon: 'dropped',
  }).map(([start, end]) => ({ start, end }))
}

export const BED_HEADER = [
  'chrom',
  'chromStart',
  'chromEnd',
  'name',
  'score',
  'strand',
  'thickStart',
  'thickEnd',
  'itemRgb',
  'blockCount',
  'blockSizes',
  'chromStarts',
  'accession',
  'description',
  'source',
  'transcript',
  'proteinStart',
  'proteinEnd',
  'evalue',
]

/** BED's 0..1000 score as ten times -log10(E), so 1e-50 scores 500 */
export function evalueScore(evalue: string) {
  const score = Math.round(-10 * Math.log10(Number(evalue)))
  return Number.isNaN(score) ? 0 : Math.min(1000, Math.max(0, score))
}

const tsvField = (s: string) => s.replaceAll(/[\t\n\r]/g, ' ')

export function bedLine(
  transcript: CodingTranscript,
  call: ProteinCall,
  blocks: { start: number; end: number }[],
) {
  const start = blocks[0]!.start
  const end = blocks.at(-1)!.end
  return [
    transcript.refName,
    start,
    end,
    tsvField(call.name),
    evalueScore(call.evalue),
    transcript.strand === 1 ? '+' : '-',
    start,
    end,
    0,
    blocks.length,
    blocks.map(b => b.end - b.start).join(','),
    blocks.map(b => b.start - start).join(','),
    tsvField(call.accession),
    tsvField(call.description),
    tsvField(call.source),
    tsvField(transcript.name),
    call.start,
    call.end,
    call.evalue,
  ].join('\t')
}
