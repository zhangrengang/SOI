'''Calculate Ka/Ks for homologous gene pairs taken from an alignment matrix.

Pairs come from the matrix itself: in every row, the cells of the two requested
columns are a homologous pair (both non-empty).  The pairs are handed to
`wgdi -ks` (WGDI 0.6.2), i.e. muscle/mafft on the pair proteins -> pal2nal back
to codons -> PAML yn00, keeping both dN/dS sets.

    soi-wgdi ks <alignment.csv> <cds.fa> <pep.faa> colnames=rename.list \\
        col1=Firmiana_major_A col2=Firmiana_major_B [prefix=..] [tmpdir=..] \\
        [align_software=muscle]

  alignment : WGDI alignment matrix (append_cols/orthomap/baitmap output)
  cds / pep : sequence files whose ids match the matrix cells
  colnames  : rename.list (<column index><TAB><name>), the same file the matrix
              was built with -- required, the copy suffix (_A/_B) only lives here
  col1/col2 : column names to pair up; P_MK (the anchor column) can be used too
  prefix    : output prefix [default: <alignment stem>.<col1>-<col2>]
  tmpdir    : intermediates dir [default: <prefix>.tmp]

Output <prefix>.ks -- WGDI's own six columns, prefixed with the two column names
so several runs can be concatenated:

    col1  col2  id1  id2  ka_NG86  ks_NG86  ka_YN00  ks_YN00

Intermediates under <prefix>.tmp/: pairs (TAB, as fed to WGDI), conf, ks (WGDI's
raw table) and wgdi-ks.log.  Nothing is cached: a rerun recomputes every pair,
so the table only depends on this run's input.

Note: WGDI swallows per-pair failures (muscle/pal2nal/yn00), so a row count below
the pair count is normal -- the log says nothing about it.  Identical sequences
(e.g. the anchor column vs its own species) come back as Ks = 0 / -0.
'''
import os
import subprocess

from .RunCmdsMP import logger
from .WGDI import Alignment
from .small_tools import mkdirs


KS_COLUMNS = ['id1', 'id2', 'ka_NG86', 'ks_NG86', 'ka_YN00', 'ks_YN00']
OUT_COLUMNS = ['col1', 'col2'] + KS_COLUMNS


def resolve_column(colnames, target, flag):
    '''Column index of `target` in the rename.list names (exact match only).'''
    hits = [i for i, name in enumerate(colnames) if name == target]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        raise SystemExit('ERROR: {}={} 在列名文件里出现 {} 次，列名必须唯一'.format(
            flag, target, len(hits)))
    shown = ', '.join(colnames[:20]) + (' ...' if len(colnames) > 20 else '')
    raise SystemExit('ERROR: {}={} 不在列名文件里（共 {} 列）。前 20 个列名: {}'.format(
        flag, target, len(colnames), shown))


def collect_pairs(alignment, i1, i2):
    '''Row-wise (col1 gene, col2 gene) pairs; both non-empty, duplicates removed.'''
    pairs = []
    seen = set()
    for _, line in alignment.indexed():
        genes = line.genes
        g1, g2 = genes[i1], genes[i2]
        if g1 is None or g2 is None or g1 == g2:
            continue
        if (g1, g2) in seen or (g2, g1) in seen:
            continue
        seen.add((g1, g2))
        pairs += [(g1, g2)]
    return pairs


def default_prefix(alignment, col1, col2):
    base = os.path.basename(alignment)
    for suffix in ('.alignment.csv', '.alignment.tsv', '.csv', '.tsv'):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
            break
    return '{}.{}-{}'.format(base, col1, col2)


def write_ks(ks_file, out_file, col1, col2):
    '''WGDI's ks table -> <prefix>.ks with the two column names prepended.'''
    n = 0
    with open(ks_file) as fin, open(out_file, 'w') as fout:
        fout.write('\t'.join(OUT_COLUMNS) + '\n')
        header = fin.readline().rstrip('\n').split('\t')
        if header != KS_COLUMNS:
            logger.warning('wgdi ks 表头与预期不同，按原样转发: {}'.format(header))
        for line in fin:
            line = line.rstrip('\n')
            if not line:
                continue
            fout.write('\t'.join([col1, col2, line]) + '\n')
            n += 1
    return n


def run_wgdi(pairs, cds, pep, tmpdir, align_software='muscle'):
    '''Write pairs/conf into tmpdir and run `wgdi -ks` there (WGDI keeps fixed
    temp file names in its cwd, so the run has to own its directory).'''
    mkdirs(tmpdir)
    pairs_file = os.path.join(tmpdir, 'pairs')
    with open(pairs_file, 'w') as f:
        for g1, g2 in pairs:
            f.write('{}\t{}\n'.format(g1, g2))
    ks_file = os.path.join(tmpdir, 'ks')
    if os.path.exists(ks_file):
        os.remove(ks_file)      # 不续跑：本次的对要完整重算
    conf = os.path.join(tmpdir, 'conf')
    with open(conf, 'w') as f:
        f.write('[ks]\n')
        f.write('cds_file = {}\n'.format(os.path.abspath(cds)))
        f.write('pep_file = {}\n'.format(os.path.abspath(pep)))
        f.write('align_software = {}\n'.format(align_software))
        f.write('pairs_file = ./pairs\n')
        f.write('ks_file = ./ks\n')
    cmd = ['wgdi', '-ks', 'conf']
    logger.info('run: {}   (cwd={})'.format(' '.join(cmd), tmpdir))
    log = os.path.join(tmpdir, 'wgdi-ks.log')
    with open(log, 'w') as fh:
        rc = subprocess.call(cmd, cwd=tmpdir, stdout=fh, stderr=subprocess.STDOUT)
    if rc != 0:
        raise SystemExit('ERROR: wgdi -ks 退出码 {}，见 {}'.format(rc, log))
    if not os.path.isfile(ks_file):
        raise SystemExit('ERROR: wgdi -ks 没有产出 {}，见 {}'.format(ks_file, log))
    return ks_file, log


def run_ks(alignment, cds, pep, col1=None, col2=None, colnames=None,
           prefix=None, tmpdir=None, align_software='muscle', **kargs):
    for flag, value in (('col1', col1), ('col2', col2), ('colnames', colnames)):
        if not value:
            raise SystemExit('ERROR: ks 需要 {}='.format(flag))
    for what, path in (('alignment', alignment), ('cds', cds),
                       ('pep', pep), ('colnames', colnames)):
        if not path or not os.path.isfile(path) or not os.path.getsize(path):
            raise SystemExit('ERROR: 缺 {} 文件: {}'.format(what, path))
    if align_software not in ('muscle', 'mafft'):
        raise SystemExit('ERROR: align_software 只支持 muscle|mafft，收到 {}'.format(
            align_software))

    aln = Alignment(alignment, colnames=colnames)
    i1 = resolve_column(aln.colnames, col1, 'col1')
    i2 = resolve_column(aln.colnames, col2, 'col2')
    if i1 == i2:
        raise SystemExit('ERROR: col1 与 col2 是同一列（{}）'.format(col1))
    with open(alignment) as f:
        width = len(f.readline().strip('\n').split(','))
    if max(i1, i2) >= width:
        raise SystemExit('ERROR: 列名文件有 {} 列，矩阵只有 {} 列，两者不配套'.format(
            len(aln.colnames), width))
    logger.info('col1={} (column {}) col2={} (column {})'.format(
        col1, i1 + 1, col2, i2 + 1))

    pairs = collect_pairs(aln, i1, i2)
    logger.info('pairs: {} (two cells non-empty in the same row, dedup)'.format(
        len(pairs)))
    if not pairs:
        raise SystemExit('ERROR: {} 与 {} 没有任何一行同时非空'.format(col1, col2))

    prefix = prefix or default_prefix(alignment, col1, col2)
    tmpdir = tmpdir or '{}.tmp'.format(prefix)
    ks_file, log = run_wgdi(pairs, cds, pep, tmpdir, align_software=align_software)
    out_file = '{}.ks'.format(prefix)
    n = write_ks(ks_file, out_file, col1, col2)
    logger.info('ks rows: {}/{} (未算出的对 wgdi 会静默跳过，见 {})'.format(
        n, len(pairs), log))
    if n == 0:
        raise SystemExit('ERROR: wgdi -ks 一行都没算出来，见 {}'.format(log))
    logger.info('done: {}'.format(out_file))
    return out_file
