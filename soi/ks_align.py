'''Calculate Ka/Ks for homologous gene pairs taken from an alignment matrix.

Pairs come from the matrix itself: in every row, the cells of the two columns of
a combination are a homologous pair (both non-empty).  The pairs are handed to
`wgdi -ks` (WGDI 0.6.2), i.e. muscle/mafft on the pair proteins -> pal2nal back
to codons -> PAML yn00, keeping both dN/dS sets.

    soi-wgdi ks <alignment.csv> <cds.fa> <pep.faa> colnames=rename.list \\
        col1=Firmiana_major_A[,Firmiana_major_B,...] [col2=...] \\
        [prefix=..] [tmpdir=..] [ncpu=1] [clean=1] [align_software=muscle]

  alignment : WGDI alignment matrix (append_cols/orthomap/baitmap output)
  cds / pep : sequence files whose ids match the matrix cells
  colnames  : rename.list (<column index><TAB><name>), the same file the matrix
              was built with -- required, the copy suffix (_A/_B) only lives here
  col1/col2 : column names, comma separated for several.  The combinations are
              col1 x col2 (unordered, duplicates dropped), so an omitted col2
              (or col2=col1) gives the internal pairwise combinations of col1.
              P_MK (the anchor column) can be used too.
  prefix    : output prefix [default: <stem>.<col1>-<col2> for a single
              combination, <stem> for several]
  tmpdir    : base dir of the intermediates [default: <prefix>.tmp]
  ncpu      : combinations run in parallel; each one is its own `wgdi -ks`
              (every process loads cds+pep into memory: the full pre-study set
              is ~2.5 GB RSS and ~30 s of startup, so keep ncpu x 2.5 GB in RAM)
  clean     : 1 (default) remove the intermediates dir once the table is written
              (a combination with no result always keeps its dir)

Output <prefix>.ks -- WGDI's own six columns, then the two column names (kept on
the right so parsers of WGDI's 6-column format still work):

    id1  id2  ka_NG86  ks_NG86  ka_YN00  ks_YN00  col1  col2

Intermediates per combination under <tmpdir>/<col1>-<col2>/: pairs (TAB, as fed
to WGDI), conf, ks (WGDI's raw table) and wgdi-ks.log.  Nothing is cached: a
rerun recomputes every pair, so the table only depends on this run's input.

Note: WGDI swallows per-pair failures (muscle/pal2nal/yn00), so a row count below
the pair count is normal -- the log says nothing about it.  Identical sequences
(e.g. the anchor column vs its own species) come back as Ks = 0 / -0.
'''
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

from .RunCmdsMP import logger
from .WGDI import Alignment
from .small_tools import mkdirs, rmdirs


KS_COLUMNS = ['id1', 'id2', 'ka_NG86', 'ks_NG86', 'ka_YN00', 'ks_YN00']
# 新加的两列放右侧：只读前 6 列的老代码（WGDI 原生 ks 表）不用改
OUT_COLUMNS = KS_COLUMNS + ['col1', 'col2']


def true_flag(value):
    '''Only 1/0 (and true/false/yes/no) -- a typo must not silently delete or
    keep the intermediates.'''
    v = str(value).strip().lower()
    if v in ('1', 'true', 'yes'):
        return True
    if v in ('0', 'false', 'no', ''):
        return False
    raise SystemExit('ERROR: clean 只认 1/0，收到 {}'.format(value))


def split_columns(value, flag):
    cols = [x.strip() for x in str(value).split(',') if x.strip()]
    if not cols:
        raise SystemExit('ERROR: {} 里没有列名'.format(flag))
    return cols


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


def column_pairs(col1s, col2s):
    '''col1 x col2, unordered, duplicates dropped, order kept (deterministic).'''
    pairs = []
    seen = set()
    for c1 in col1s:
        for c2 in col2s:
            if c1 == c2:
                continue
            key = tuple(sorted((c1, c2)))
            if key in seen:
                continue
            seen.add(key)
            pairs += [(c1, c2)]
    return pairs


def safe_name(name):
    return re.sub(r'[^A-Za-z0-9._-]', '_', name)


def collect_pairs(alignment, groups):
    '''One pass over the matrix; {group: [(g1, g2), ...]} for every combination.

    group = (index1, index2), the column indices of the two cells in a row.'''
    d_pairs = dict((g, []) for g in groups)
    seen = dict((g, set()) for g in groups)
    for _, line in alignment.indexed():
        genes = line.genes
        for g in groups:
            g1, g2 = genes[g[0]], genes[g[1]]
            if g1 is None or g2 is None or g1 == g2:
                continue
            if (g1, g2) in seen[g] or (g2, g1) in seen[g]:
                continue
            seen[g].add((g1, g2))
            d_pairs[g] += [(g1, g2)]
    return d_pairs


def default_prefix(alignment, names):
    base = os.path.basename(alignment)
    for suffix in ('.alignment.csv', '.alignment.tsv', '.csv', '.tsv'):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
            break
    if len(names) == 1:
        return '{}.{}-{}'.format(base, safe_name(names[0][0]), safe_name(names[0][1]))
    return base


def run_wgdi(pairs, cds, pep, workdir, align_software='muscle'):
    '''Write pairs/conf into workdir and run `wgdi -ks` there (WGDI keeps fixed
    temp file names in its cwd, so every combination needs its own directory).'''
    mkdirs(workdir)
    with open(os.path.join(workdir, 'pairs'), 'w') as f:
        for g1, g2 in pairs:
            f.write('{}\t{}\n'.format(g1, g2))
    ks_file = os.path.join(workdir, 'ks')
    if os.path.exists(ks_file):
        os.remove(ks_file)      # 不续跑：本次的对要完整重算
    conf = os.path.join(workdir, 'conf')
    with open(conf, 'w') as f:
        f.write('[ks]\n')
        f.write('cds_file = {}\n'.format(os.path.abspath(cds)))
        f.write('pep_file = {}\n'.format(os.path.abspath(pep)))
        f.write('align_software = {}\n'.format(align_software))
        f.write('pairs_file = ./pairs\n')
        f.write('ks_file = ./ks\n')
    log = os.path.join(workdir, 'wgdi-ks.log')
    with open(log, 'w') as fh:
        rc = subprocess.call(['wgdi', '-ks', 'conf'], cwd=workdir,
                             stdout=fh, stderr=subprocess.STDOUT)
    if rc != 0:
        raise RuntimeError('wgdi -ks 退出码 {}，见 {}'.format(rc, log))
    if not os.path.isfile(ks_file):
        raise RuntimeError('wgdi -ks 没有产出 {}，见 {}'.format(ks_file, log))
    return ks_file, log


def read_ks(ks_file, col1, col2):
    '''WGDI's ks table -> rows with the two column names appended on the right.'''
    rows = []
    with open(ks_file) as fin:
        header = fin.readline().rstrip('\n').split('\t')
        if header != KS_COLUMNS:
            logger.warning('wgdi ks 表头与预期不同，按原样转发: {}'.format(header))
        for line in fin:
            line = line.rstrip('\n')
            if line:
                rows += ['{}\t{}\t{}'.format(line, col1, col2)]
    return rows


def run_ks(alignment, cds, pep, col1=None, col2=None, colnames=None,
           prefix=None, tmpdir=None, ncpu=1, clean=1,
           align_software='muscle', **kargs):
    if not col1:
        raise SystemExit('ERROR: ks 需要 col1=')
    if not colnames:
        raise SystemExit('ERROR: ks 需要 colnames=')
    for what, path in (('alignment', alignment), ('cds', cds),
                       ('pep', pep), ('colnames', colnames)):
        if not path or not os.path.isfile(path) or not os.path.getsize(path):
            raise SystemExit('ERROR: 缺 {} 文件: {}'.format(what, path))
    if align_software not in ('muscle', 'mafft'):
        raise SystemExit('ERROR: align_software 只支持 muscle|mafft，收到 {}'.format(
            align_software))
    ncpu = int(ncpu)
    if ncpu < 1:
        raise SystemExit('ERROR: ncpu 至少 1，收到 {}'.format(ncpu))
    clean = true_flag(clean)

    col1s = split_columns(col1, 'col1')
    col2s = split_columns(col2, 'col2') if col2 else col1s  # 省略 col2 = col1 内部组合
    names = column_pairs(col1s, col2s)
    if not names:
        raise SystemExit('ERROR: 组合不出任何一对（去重后只有一列；同一列不能自比，'
                         '多列请用逗号分隔 col1=a,b）')

    aln = Alignment(alignment, colnames=colnames)
    idx = {}
    for name in set([c for pair in names for c in pair]):
        idx[name] = resolve_column(aln.colnames, name,
                                   'col1' if name in col1s else 'col2')
    with open(alignment) as f:
        width = len(f.readline().strip('\n').split(','))
    if max(idx.values()) >= width:
        raise SystemExit('ERROR: 列名文件有 {} 列，矩阵只有 {} 列，两者不配套'.format(
            len(aln.colnames), width))

    d_pairs = collect_pairs(aln, [(idx[c1], idx[c2]) for c1, c2 in names])
    jobs = []
    for c1, c2 in names:
        pairs = d_pairs[(idx[c1], idx[c2])]
        logger.info('combination {} x {}: columns {}/{}, {} pairs'.format(
            c1, c2, idx[c1] + 1, idx[c2] + 1, len(pairs)))
        if pairs:
            jobs += [(c1, c2, '{}-{}'.format(safe_name(c1), safe_name(c2)), pairs)]
        else:
            logger.warning('combination {} x {} 没有任何一行同时非空，跳过'.format(c1, c2))
    if not jobs:
        raise SystemExit('ERROR: 所有组合都没有同时非空的行')

    prefix = prefix or default_prefix(alignment, [(c1, c2) for c1, c2, _, _ in jobs])
    base = tmpdir or '{}.tmp'.format(prefix)
    ncpu = min(ncpu, len(jobs))
    logger.info('{} combination(s) with pairs, ncpu={}, tmpdir={}'.format(
        len(jobs), ncpu, base))

    def one(job):
        c1, c2, tag, pairs = job
        ks_file, log = run_wgdi(pairs, cds, pep, os.path.join(base, tag),
                                align_software=align_software)
        return c1, c2, len(pairs), read_ks(ks_file, c1, c2), log

    if ncpu == 1:
        results = [one(job) for job in jobs]
    else:
        with ThreadPoolExecutor(max_workers=ncpu) as pool:
            results = list(pool.map(one, jobs))

    out_file = '{}.ks'.format(prefix)
    n_total = 0
    bad = []
    with open(out_file, 'w') as fout:
        fout.write('\t'.join(OUT_COLUMNS) + '\n')
        for c1, c2, n_pairs, rows, log in results:
            n_total += len(rows)
            if not rows:
                bad += [(c1, c2, log)]
            fout.write(''.join('{}\n'.format(r) for r in rows))
            logger.info('{} x {}: {}/{} rows'.format(c1, c2, len(rows), n_pairs))
    logger.info('done: {} ({} rows from {} combination(s))'.format(
        out_file, n_total, len(jobs)))
    if bad:
        # 有组合一行都没算出来：不 clean，把日志路径报出来（证据别删）
        for c1, c2, log in bad:
            logger.error('{} x {}: wgdi -ks 一行都没算出来，见 {}'.format(c1, c2, log))
        raise SystemExit('ERROR: {} 个组合没有结果，中间件已保留在 {}'.format(
            len(bad), base))
    if clean:
        rmdirs(base)
        logger.info('cleaned: {}'.format(base))
    else:
        logger.info('kept intermediates: {}'.format(base))
    return out_file
