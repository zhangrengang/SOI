import sys
import os
import re
import itertools
import numpy as np
from collections import Counter, OrderedDict
from Bio import SeqIO
import matplotlib.pyplot as plt
from .mcscan import Gff, XGff, ColinearGroups, KaKsParser, seq2dict, Collinearity
from .OrthoFinder import catAln, format_id_for_iqtree
from lazy_property import LazyWritableProperty as lazyproperty
from .small_tools import mkdirs, flatten, test_s, test_f, parse_kargs
from .RunCmdsMP import run_cmd, run_job, logger
from .style import format_species_label, format_species_title

def ogid_name(i):
    '''Per-family id of matrix row i — the name genetrees gives its tmp files.'''
    return 'XG{}'.format(i)


sg_colors = ['#f9c00c', '#00b9f1', '#7200da', '#f9320c', '#00b8a9']


class TPM:
    '''Parser for TMP table'''

    def __init__(self, tpmfile):
        self.tpmfile = tpmfile

    def __iter__(self):
        return self._parse()

    def _parse(self):
        for i, line in enumerate(open(self.tpmfile)):
            if i == 0 or line.startswith('gene'):
                continue
            yield TPMLine(line)

    def to_dict(self):
        d = {}
        for line in self:
            d[line.gene] = line.mean
        return d


class TPMLine:
    def __init__(self, line):
        temp = line.strip().split()
        self.gene = temp[0]
        self.exps = list(map(float, temp[1:]))

    @property
    def mean(self):
        return np.mean(self.exps)


class AK:
    """Parser for WGDI ancestor.txt+"""

    def __init__(self, akfile):
        self.akfile = akfile

    def __iter__(self):
        return self._parse()

    def _parse(self):
        segments = []
        for line in self._iter_lines():
            segment = Segment(line)
            if segments and segment.chrom != segments[-1].chrom:
                yield Chromosome(segments)
                segments = []
            segments += [segment]
        yield Chromosome(segments)

    def _parse_line(self):
        for line in self._iter_lines():
            yield Segment(line)

    def _iter_lines(self):
        for line in open(self.akfile):
            if line.startswith('#'):
                continue
            yield line

    def map_to_raw_coord(self, gff, chrmap=None):
        d_chr = Collinearity(chrmap=chrmap).map_chr()
        d_index = XGff(gff).get_index()
        for line in self._parse_line():
            gene1 = d_index[(line.chrom, line.start)]
            gene2 = d_index[(line.chrom, line.end)]
            start, end = gene1.start, gene2.end
            chrom = d_chr.get(line.chrom, line.chrom)
            line.chrom, line.start, line.end = chrom, start, end
            yield line

    def lazy_lines(self, gene_axis=True, **kargs):
        is_order = self.is_order()
        if not gene_axis and is_order:
            return self.map_to_raw_coord(**kargs)
        return self._parse_line()

    def is_order(self, ):
        ends = [seg.end for seg in self._parse_line()]
        if max(ends) > 2e6:
            return False
        return True

    def plot(self, sort_by_sg=True, outfig=None, bar_width=0.5,
             hatchs=['//', r'\\', '++', 'xx', '--'],
             plot_labels=True, min_segment=50):
        chromosomes = list(self)
        subgenomes = set([])
        for chromosome in chromosomes:
            for segment in chromosome:
                subgenomes.add(segment.subgenome)
        subgenomes = sorted(subgenomes)
        if len(subgenomes) == 1 or not hatchs:
            hatchs = [None] * len(subgenomes)
        if len(subgenomes) == 1:
            sort_by_sg = False
        d_hatchs = dict(list(zip(subgenomes, hatchs)))
        chromosomes = sorted(chromosomes, key=lambda x: int(x.label))
        if sort_by_sg:
            chromosomes = sorted(
                chromosomes, key=lambda x: x.longest_subgenome)
        labels = [chrom.label for chrom in chromosomes]
        if not outfig:
            outfig = self.akfile + '.pdf'

        import matplotlib.pyplot as plt
        import matplotlib as mpl

        Nchrom = len(chromosomes)
        width = Nchrom*1.0 / 3
        plt.figure(figsize=(width, 5))
        ax = plt.subplot(111)
        for i, chrom in enumerate(chromosomes):
            label = chrom.chrom
            yoffset = 0
            for seg in chrom:
                color, length, hatch = seg.color, len(
                    seg), d_hatchs[seg.subgenome]
                if length < min_segment:
                    color = 'white'
                plt.bar(i, length, width=bar_width, color=color,
                        bottom=yoffset, hatch=hatch, align='center')
                yoffset += length
        ax.tick_params('x', which='major', length=0, labelsize=15)
        ax.xaxis.set_tick_params(length=0)
        ax.spines['right'].set_color('none')
        ax.spines['top'].set_color('none')
        ax.spines['left'].set_color('none')
        ax.spines['bottom'].set_color('none')
        ax.yaxis.set_ticks([])
        ax.xaxis.set_ticks([])
        xlabel = '$x$ = {}'.format(Nchrom)
        plt.ylabel('')
        plt.savefig(outfig, bbox_inches='tight', transparent=True)

    def plot_dotplot(self, ax=None, d_offset={}, gff=None, align='center', xy=1,  axis='x', width=0.5, label=True, gene_axis=False, fontsize=10, color_fn=None):
        bar = plt.bar if axis == 'y' else plt.barh
        has_lab = False
        texts = []
        for sgement in self.lazy_lines(gene_axis, gff=gff):
            if sgement.chrom not in d_offset:
                continue
            offset = d_offset[sgement.chrom] + sgement.start
            lab = sgement.label if label else None
            color = color_fn(sgement) if color_fn else sgement.color
            bar(xy, len(sgement), width, offset,
                color=color, align=align, )
            if not lab:
                continue
            has_lab = True
            if axis == 'x':
                x = offset + len(sgement)/2
                y = xy + width*1.05
                text = plt.text(x, y, lab, horizontalalignment='center',
                                verticalalignment='bottom', fontsize=fontsize)
            elif axis == 'y':
                x = xy + width*1.07
                y = offset + len(sgement)/2
                text = plt.text(x, y, lab, horizontalalignment='left',
                                verticalalignment='center', fontsize=fontsize, rotation=90)
            texts += [text]
        return has_lab

    def to_jcvi(self, gene_axis=False, gff=None, outpre='jcvi'):
        f1 = open(outpre+'.bed', 'w')
        f2 = open(outpre+'.idmap', 'w')
        for seg in self.lazy_lines(gene_axis, gff=gff):
            line = [seg.chrom, seg.start, seg.end, seg.id]
            print('\t'.join(map(str, line)), file=f1)
            line = [seg.id, seg.id, seg.color]
            print('\t'.join(map(str, line)), file=f2)
        f1.close()
        f2.close()


def _adjust_text(*args):
    from adjustText import adjust_text
    adjust_text(*args)


class Chromosome:
    def __init__(self, segments):
        self.segments = segments

    def __iter__(self):
        return iter(self.segments)

    def __len__(self):
        return sum(map(len, self.segments))

    @property
    def chrom(self):
        return self.segments[0].chrom

    @property
    def label(self):
        return re.compile(r'(\d+)').search(self.chrom).groups()[0]

    @property
    def longest_subgenome(self):
        super_segments = []
        for subgenome, segments in itertools.groupby(
                sorted(self.segments, key=lambda x: x.subgenome),
                key=lambda x: x.subgenome):
            segments = Chromosome(list(segments))
            segments.subgenome = subgenome
            super_segments += [segments]
        return max(super_segments, key=lambda x: len(x)).subgenome


class Segment:
    def __init__(self, line):
        temp = line.strip().split()
        self.chrom, self.start, self.end, self.color, self.subgenome = \
            temp[:5]
        self.start, self.end = int(self.start), int(self.end)
        self.subgenome = int(self.subgenome)
        try:  #plus format
            self.label = temp[5]
        except IndexError:
            self.label = None

    def __len__(self):
        return self.end - self.start + 1

    @lazyproperty
    def id(self):
        return '{}:{}-{}|{}'.format(self.chrom, self.start, self.end, self.subgenome)

    def __repr__(self):
        return self.id

    def write(self, fout):
        print('\t'.join(map(str, (self.chrom, self.start, self.end, self.color,
                        self.subgenome))), file=fout)


def stats_besthits(alignment, pol_indice, dip_indice, labels, blasts):
    from Blast import MultiBlastOut
    logger.info('loading {}'.format(blasts))
    d_besthits = MultiBlastOut(blasts).filter_besthit(pair=True)
    logger.info('loading {}'.format(alignment))
    polAlns = Alignment(alignment, indice=pol_indice)
    dipAlns = Alignment(alignment, indice=dip_indice)
    d_count = {}
    x, y = 0, 0
    for polAln, dipAln in zip(polAlns, dipAlns):
        if dipAln.missing_rate > 0:
            continue
        i = 0
        for polG, polSP in zip(polAln.genes, polAln.species):
            i += 1
            if polG is None:
                continue
            y += 1
            bls = []
            j = 0
            for dipG, dipSP in zip(dipAln.genes, dipAln.species):
                j += 1
                key = (polG, dipG)
                if not key in d_besthits:
                    continue
                bl = d_besthits[key]
                bl.sp, bl.idx = dipSP, j
                bls += [bl]
            if len(bls) != j:
                x += 1
                if x < 10:
                    print(key, file=sys.stderr)
                elif x == 10:
                    print('...', file=sys.stderr)
                continue
            if len(bls) == 0:
                print(key, file=sys.stderr)
                continue
            best = max(bls, key=lambda x: x.bitscore)
            bestSp = best.sp
            key1, key2 = (i, polSP), (best.idx, bestSp)
            try:
                d_count[key1][key2] += 1
            except KeyError:
                try:
                    d_count[key1][key2] = 1
                except KeyError:
                    d_count[key1] = {key2: 1}
    print(x, 'errors;', y, 'valid', file=sys.stderr)
    line = ['sg_i', 'sg_lab', 'polyploid',
            'prog_i', 'diploid', 'count', 'percent']
    print('\t'.join(map(str, line)))
    for (i, polSP), d_count2 in sorted(d_count.items()):
        s_count = 0
        for (j, bestSp), count in sorted(d_count2.items()):
            s_count += count
        for (j, bestSp), count in sorted(d_count2.items()):
            line = i, labels[i-1], polSP, j, bestSp, count, 1e2*count/s_count
            print('\t'.join(map(str, line)))


def set_color_for_jcvi(alignment, bed,  gff, simples):
    d_genes = Gff(gff).get_indexed_genes()
    alns = Alignment(alignment)
    for line in open(bed):
        temp = line.strip().split()
        sp, g1, g2, color = temp[:4]
        lines = alns.fetch(g1, g2)
        array = np.array([line.genes for line in lines])
        blocks = []
        for col in range(array.shape[1]):
            genes = array[:, col]
            block = group_genes(genes, d_genes)
            block = (block[0], block[-1])
            print(block)
            blocks += [block]
        for simple in simples:
            outfile = simple + '.2'
            overlap_and_color_simple(simple, outfile, blocks, d_genes, color)


def overlap_and_color_simple(simple, outfile, blocks, d_genes, color):
    f = open(outfile, 'w')
    for line in open(simple):
        line = line.split('*')[-1]
        temp = line.strip().split()
        b1g1, b1g2, b2g1, b2g2 = temp[:4]
        if overlap_blocks(b1g1, b1g2, blocks, d_genes) and \
                overlap_blocks(b2g1, b2g2, blocks, d_genes):
            line = color + '*' + line
        f.write(line)
    f.close()


def overlap_blocks(g1, g2, blocks, d_genes, min_cov=0.1):
    g1, g2 = d_genes[g1], d_genes[g2]
    if g1.index > g2.index:
        g1, g2 = g2, g1
    for xg1, xg2 in blocks:
        xg1, xg2 = d_genes[xg1], d_genes[xg2]
        if len({g1.chrom, g2.chrom, xg1.chrom, xg2.chrom}) > 1:
            continue
        if xg1.index > xg2.index:
            xg1, xg2 = xg2, xg1
        cov = min(g2.index, xg2.index) - max(g1.index, xg1.index)
        if not cov > 0:
            continue
        if 1.0 * cov / abs(g2.index-g1.index) < min_cov and \
                1.0 * cov / abs(xg2.index-xg1.index) < min_cov:
            continue
        return True
    return False


def group_genes(genes, d_genes, max_dist=50):
    genes = [g for g in genes if g]
    genes = sorted(genes, key=lambda x: (d_genes[x].chrom, d_genes[x].index))
    gene = genes[0]
    last_chrom, last_index = d_genes[gene].chrom, d_genes[gene].index
    bins = [[gene]]
    for gene in genes[1:]:
        chrom, index = d_genes[gene].chrom, d_genes[gene].index
        if chrom == last_chrom and index-last_index < max_dist:
            bins[-1] += [gene]
        else:
            bins += [[gene]]
        last_chrom, last_index = chrom, index
    return max(bins, key=lambda x: len(x))



def plot_depth_violin(depthfile, outfigs=None, retained_only=True, all_genes=False, drop_zero=True,
                      normalize=True, norm_by='median', ylim=(0, 3), colors=None,
                      alpha=0.5, ref=None, title=None, figsize=None, dpi=300, **kargs):
    '''每个亚基因组拷贝的深度分布：小提琴图 + 中值线（compmap 深度表专用）。

    depthfile: soi-wgdi compmap 产出的 <prefix>.depth.tsv，列 gene/copy/retained/depth。
        新版（流式）表带表头且只含完全保留行；旧版（非流式）表无表头、含全部参考基因
        （非保留行 copy=NA、retained=0），两种都吃。
    默认只取 retained==1（完全保留）的位点，并先标准化：深度 / 所选位点深度的总平均。
    于是各拷贝可直接横向比较：中值齐平在 1 附近 = 深度均匀（单向判据，不均匀 -> 不共享
    WGD，反之不成立）。
    outfigs 给 .pdf 路径，同时出同名 .png；返回 [(copy, 中值), ...]。
    '''
    if all_genes:          # 不过滤保留性：用表里所有 (基因,拷贝) 行（默认关）
        retained_only = False
    d_copy = {}
    nzero = 0
    for line in open(depthfile):
        arr = line.rstrip('\n').split('\t')
        if len(arr) < 4:
            continue
        gene, copy, retained, depth = arr[:4]
        if gene == 'gene' and copy == 'copy':       # 表头
            continue
        if retained_only and retained != '1':
            continue
        if copy in ('', 'NA'):
            continue
        try:
            d = float(depth)
        except ValueError:
            continue
        if drop_zero and d == 0:      # 深度 0 = 该位点在这份 reads 里没覆盖，画分布要剔掉
            nzero += 1
            continue
        d_copy.setdefault(copy, []).append(d)
    if not d_copy:
        raise ValueError('no retained depth records in {}'.format(depthfile))
    if nzero:
        logger.info('depth violin: dropped {} zero-depth loci'.format(nzero))
    copies = list(d_copy)        # 保持表内出现顺序（= rename.list 的拷贝顺序）
    d_arr = {c: np.array(d_copy[c], dtype=float) for c in copies}
    nloci = min(len(d_arr[c]) for c in copies)
    # 压掉 matplotlib/fontTools 写 PDF 时的字体子集化 INFO 噪音（maxp pruned / glyph subsetted 之类）
    import logging as _logging
    for _n in ('fontTools', 'matplotlib.font_manager'):
        _logging.getLogger(_n).setLevel(_logging.WARNING)
    # 深度分布有长尾（本例最大 131.8x）：y 轴上限定死，下界按分位取（数据驱动）
    pooled = np.concatenate([d_arr[c] for c in copies])
    if normalize:
        if norm_by == 'median':          # 长尾（靶向捕获效率差异大）时用中位数当分母更稳
            mu = float(np.median(pooled))
        elif norm_by == 'mean':
            mu = float(pooled.mean())
        else:
            raise ValueError("norm_by must be 'mean' or 'median', got {}".format(norm_by))
    else:
        mu = 1.0
    lo = 0.0 if (not ylim or ylim[0] is None) else float(ylim[0])
    hi = float(pooled.max()) / mu if (not ylim or ylim[1] is None) else float(ylim[1])
    if figsize is None:
        # 宽度随亚基因组数量调节（每个拷贝 0.75 英寸 + 两侧余量），整体比原来小
        figsize = (0.75 * len(copies) + 1.3, 3.6)
    if colors is None:
        colors = sg_colors
    # 自己算 KDE 并用 fill_betweenx 画：matplotlib 的 violinplot 把密度网格铺在
    # 数据全量程上（本例 0-131x），可见窗口里只剩两三个采样点 -> 平滑曲线变折线；
    # 这里把网格固定铺在 [lo, hi]（256 点），数据仍用全量（不在边界堆积）
    from scipy.stats import gaussian_kde
    ygrid = np.linspace(lo, hi, 256)
    fig, ax = plt.subplots(figsize=figsize)
    n_out = 0
    for i, c in enumerate(copies):
        v = d_arr[c] / mu
        # KDE 只用窗口内的点：长尾（靶向捕获）会把 Scott 规则的核宽撑到极大，
        # 窗口内密度近似常数 -> 小提琴变等粗柱子。中值/均值仍按全量数据算。
        vw = v[(v >= lo) & (v <= hi)]
        n_out += len(v) - len(vw)
        if len(vw) < 2:
            vw = v
        dens = gaussian_kde(vw)(ygrid)
        w = dens / dens.max() * 0.4        # 每把琴按自身峰值定宽
        ax.fill_betweenx(ygrid, i + 1 - w, i + 1 + w,
                         facecolor=colors[i % len(colors)], alpha=alpha,
                         edgecolor='#333333', linewidth=0.6, zorder=2)
        m = float(np.median(v))
        ax.plot([i + 1], [m], marker='o', color='black', markersize=4.2,
                linestyle='none', zorder=4)
        logger.info('copy {}: n={} mean {:.2f}x median {:.3f}x'.format(
            c, len(d_arr[c]), d_arr[c].mean() / mu, m))
    ax.set_ylim(lo, hi)
    logger.info('depth violin: {} x {} loci/copy, norm_by={} (divisor {:.3f}), ylim {:.3f}-{:.3f}; '
        '{} loci outside the window used only for median/mean'.format(
        len(copies), nloci, norm_by, mu, lo, hi, n_out))
    ax.axhline(1.0, color='#888888', ls='--', lw=0.8, zorder=1)
    ax.set_xticks(range(1, len(copies) + 1))
    ax.set_xticklabels(copies)
    ax.set_xlabel('Subgenome')
    ax.set_ylabel('Normalized depth' if normalize else 'Depth')
    sub = 'reads competitively mapped onto the reference subgenomes'
    if normalize:
        sub += '; depth normalized to the {}'.format(norm_by)
    if title:                                    # 只认显式传入的 title；缺省不画
        t, tstyle = format_species_title(title)
        ax.set_title(t, fontstyle=tstyle, pad=20)
    if outfigs:
        fig.savefig(outfigs, bbox_inches='tight')
        fig.savefig(str(outfigs)[:-4] + '.png', dpi=dpi, bbox_inches='tight')
        logger.info('Written {} (+ .png)'.format(outfigs))
    plt.close(fig)
    return [(c, float(np.median(d_arr[c] / mu))) for c in copies]

class Alignment:
    '''Parser for WGDI -a output (alignment file)'''

    def __init__(self, alignment, indice=None, idmap=None, colnames=None, **kargs):
        self.alignment = alignment
        self.indice = self.parse_indice(indice)  # cut columns
        if idmap is None and colnames is not None:
            idmap = colnames
        try:
            self.idmap = self.parse_idmap(idmap)  # idx - name * unique ID
        except:
            self.idmap = None
        self.colnames = self.parse_colnames(colnames)  # names    * repeat allowed
        if self.indice is not None and colnames is not None:
            # cut colnames along with indice, keep consistent with line.genes
            self.colnames = [self.colnames[i] for i in sorted(self.indice)]

    def __iter__(self):
        return self._parse()

    def indexed(self, start=1):
        '''Iterate lines together with their row number (1-based). This is the
        numbering behind the 'XG' ids shared by compmap and genetrees, so ids
        of the same row agree across subcommands.'''
        for i, line in enumerate(self._parse(), start):
            yield i, line

    def _parse(self):
        for line in open(self.alignment):
            yield AlignmentLine(line, self.indice)

    def parse_colnames(self, colnames):
        if colnames is None:
            return self.species
        names = []
        for line in open(colnames):
            tmp = line.strip().split()
            try:
                name = tmp[1]
            except IndexError:
                name = tmp[0]
            names += [name]
        return names

    def to_array(self):
        return np.array([line.genes for line in self])

    def fillstat(self, design=None, fout=sys.stdout, **kargs):
        """按 design 的 ref 组统计每个样本的填充分布（行口径分单/部分/满拷贝 + 格子口径）。

        统一口径（两种流程可比）：分母 target_rows = 该组 ref 全部拷贝列都非空的行数
          rows_filled  = 至少一个拷贝列有基因的行
          rows_single  = 恰 1 个拷贝列有基因（单拷贝）
          rows_partial = 2 .. copies-1 列有基因（部分/半拷贝）
          rows_full    = 全部 copies 列都有基因（满拷贝）
          cells_filled = 这些行内被填的格子总数；cells_max = target_rows * copies
          pct_rows     = rows_filled/target_rows
          pct_single/partial/full = 对应行数/rows_filled
          pct_cells    = cells_filled/cells_max
        """
        if design is None:
            raise ValueError('fillstat: need design=<species.design>')
        from collections import Counter, OrderedDict
        grp = OrderedDict()
        for line in open(design):
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            tmp = line.rstrip('\n').split('\t')
            if len(tmp) < 3:
                continue
            sp, rf = tmp[1].strip(), tmp[2].strip()
            if not sp or not rf:
                continue
            grp.setdefault(rf, [])
            if sp not in grp[rf]:
                grp[rf].append(sp)
        cols = self.colnames
        if not cols:
            raise ValueError('fillstat: 缺 colnames=（列名文件）')

        def _cols(name):
            return [i for i, c in enumerate(cols) if c == name or c.startswith(name + '_')]

        refc = {rf: _cols(rf) for rf in grp}
        sampc = {sp: _cols(sp) for rf in grp for sp in grp[rf]}
        target = Counter()
        dist = {sp: Counter() for sp in sampc}
        cells = Counter()
        for line in self:
            genes = line.genes
            for rf, jj in refc.items():
                if all(j < len(genes) and genes[j] is not None for j in jj):
                    target[rf] += 1
            for sp, jj in sampc.items():
                n = sum(1 for j in jj if j < len(genes) and genes[j] is not None)
                dist[sp][n] += 1
                cells[sp] += n
        header = ['ref', 'sample', 'target_rows', 'copies', 'rows_filled',
                  'rows_single', 'rows_partial', 'rows_full', 'cells_filled',
                  'pct_rows', 'pct_single', 'pct_partial', 'pct_full', 'pct_cells']
        print('\t'.join(header), file=fout)
        for rf in grp:
            T = target[rf]
            for sp in sorted(grp[rf], key=lambda x: (-sum(v for k, v in dist[x].items() if k >= 1), x)):
                C = len(sampc[sp])
                d = dist[sp]
                filled = sum(v for k, v in d.items() if k >= 1)
                single = d.get(1, 0)
                full = d.get(C, 0) if C else 0
                partial = filled - single - full
                line = [rf, sp, T, C, filled, single, partial, full, cells[sp],
                        '%.2f' % (100.0 * filled / T if T else 0),
                        '%.2f' % (100.0 * single / filled if filled else 0),
                        '%.2f' % (100.0 * partial / filled if filled else 0),
                        '%.2f' % (100.0 * full / filled if filled else 0),
                        '%.2f' % (100.0 * cells[sp] / (T * C) if T and C else 0)]
                print('\t'.join(map(str, line)), file=fout)

    def stat_sps(self, prefix='stat_sps'):  # by species
        f1 = open(prefix+'.copy', 'w')
        f2 = open(prefix+'.ngenes', 'w')
        line = ['copy', 'freq', 'column']
        print('\t'.join(line), file=f1)
        line = ['freq', 'column']  # total gene number, sp
        print('\t'.join(line), file=f2)

        for sp in sorted(set(self.colnames), key=lambda x: self.colnames.index(x)):
            idx = [i for i, nm in enumerate(self.colnames) if nm == sp]
            self.indice = idx
            n, copy = 0, []
            for line in self:
                genes = [g for g in line.genes if g is not None]
                ng = len(genes)
                n += ng
                copy += [ng]
            for c, freq in list(Counter(copy).items()):
                line = [c, freq, sp]
                line = list(map(str, line))
                print('\t'.join(line), file=f1)
            line = [n, sp]
            line = list(map(str, line))
            print('\t'.join(line), file=f2)

    def parse_by_species(self):
        for sp in sorted(set(self.colnames), key=lambda x: self.colnames.index(x)):
            idx = [i for i, nm in enumerate(self.colnames) if nm == sp]
            self.indice = idx
            yield sp, self, idx

    def get_high_retain(self, min_retain=1, fout=sys.stdout, **kargs):
        line = ['gene', 'species', 'group', 'xg']
        print('\t'.join(line), file=fout)
        for sp, lines, _ in self.parse_by_species():
            i = 0
            for line in lines:
                i += 1
                if 1 - line.missing_rate < min_retain:
                    continue
                for gene, xsp in line.nonmissing:
                    gname = gene.split('|', 1)[1]
                    line = [gname, xsp, sp, i]
                    line = list(map(str, line))
                    print('\t'.join(line), file=fout)

    def get_high_loss(self, max_copy=1, fout=sys.stdout, **kargs):
        line = ['gene', 'species', 'group', 'xg']
        print('\t'.join(line), file=fout)
        for sp, lines, _ in self.parse_by_species():
            i = 0
            for line in lines:
                i += 1
                genes = [g for g in line.genes if g is not None]
                if len(genes) > max_copy:
                    continue
                for gene, xsp in line.nonmissing:
                    gname = gene.split('|', 1)[1]
                    line = [gname, xsp, sp, i]
                    line = list(map(str, line))
                    print('\t'.join(line), file=fout)

    def to_bimat(self, fout=sys.stdout, start=1):
        array = self.to_array()
        for col in range(start, array.shape[1]):
            genes = array[:, col]
            id = self.colnames[col]
            seq = []
            for gene in genes:
                bs = 0 if gene is None else 1
                seq += [bs]
            seq = ''.join(map(str, seq))
            print('>{}\n{}'.format(id, seq), file=fout)

    def stat_sgs(self, prefix='stat_sgs'):  # by subgenome
        array = self.to_array()
        f1 = open(prefix+'.loss', 'w')
        f2 = open(prefix+'.retain', 'w')
        f3 = open(prefix+'.retained.all', 'w')

        line = ['loss', 'freq', 'column']
        print('\t'.join(line), file=f1)
        line = ['retain', 'freq', 'column']
        print('\t'.join(line), file=f2)
        line = ['freq', 'column']
        print('\t'.join(line), file=f3)

        for col in range(array.shape[1]):
            genes = array[:, col]
            loss, retain = [0], [0]
            xfreq = 0
            for gene in genes:
                if gene is None:
                    loss[-1] += 1
                    retain += [0]
                else:
                    xfreq += 1
                    loss += [0]
                    retain[-1] += 1
            for c, freq in list(Counter(loss).items()):
                line = [c, freq, self.colnames[col]]
                line = list(map(str, line))
                print('\t'.join(line), file=f1)
            for c, freq in list(Counter(retain).items()):
                line = [c, freq, self.colnames[col]]
                line = list(map(str, line))
                print('\t'.join(line), file=f2)
            line = [xfreq, self.colnames[col]]
            line = list(map(str, line))
            print('\t'.join(line), file=f3)
        for f in (f1, f2, f3):
            f.close()

    def parse_idmap(self, idmap):
        if idmap is None:
            return idmap
        ids = [line.strip().split()[1] for line in open(idmap)]
        if self.indice is not None:
            ids = [ids[i] for i in sorted(self.indice)]
        return ids

    def parse_indice(self, indice):
        if indice is None:
            return indice
        i = []
        for x in indice.strip(',').split(','):
            x = x.strip()
            if '-' in x:
                a, b = x.split('-')
                i += list(range(int(a)-1, int(b)))
            else:
                i += [int(x)-1]
        return i

    @property
    def species(self):
        sps = []
        for line in self:
            if not sps:
                sps = line.species
                continue
            idx = [i for i, sp in enumerate(sps) if sp is None]
            if not idx:
                break
            for i in idx:
                sps[i] = line.species[i]
        # number
        d_count = Counter(sps)
        d_counter = {sp: 0 for sp in d_count}
        for i, sp in enumerate(sps):
            if d_count[sp] == 1:
                continue
            d_counter[sp] += 1
            sp = '{}_{}'.format(sp, d_counter[sp])
            sps[i] = sp
        return sps

    def sg_exp(self, expfile, norm=False, max_missing=0, fout=sys.stdout, min_tpm=1, **kargs):
        d_exp = TPM(expfile).to_dict()
        logger.info('{} TPM loaded'.format(len(d_exp)))
        for sp, lines, idx in self.parse_by_species():
            for line in lines:
                if line.missing_rate > max_missing:
                    continue
                genes = [g if g is None else g.split(
                    '|', 1)[-1] for g in line.genes]
                exps = [d_exp.get(g, 0) for g in genes]
                _sum = sum(exps)
                if _sum < min_tpm:
                    continue
                if norm:  # normalize
                    exps = [1.0*e/_sum for e in exps]
                for i, exp in enumerate(exps):
                    if not norm and exp == 0:
                        continue
                    try:
                        sg = self.idmap[idx[i]]
                    except:
                        sg = 'sg{}'.format(i)
                    line = [sg, exp, genes[i], sp]
                    line = list(map(str, line))
                    print('\t'.join(line), file=fout)

    def sg_pair(self, fout=sys.stdout):
        for line in self:
            for (i1, g1), (i2, g2) in itertools.combinations(enumerate(line.genes), 2):
                if g1 is None or g2 is None:
                    continue
                id1, id2 = self.idmap[i1], self.idmap[i2]
                line = [g1, g2, '-'.join([id1, id2])]
                print('\t'.join(line), file=fout)

    def fetch(self, g1, g2):
        lines = []
        strat = False
        for line in self:
            if g1 in set(line.genes):
                strat = True
            if strat:
                lines += [line]
            if g2 in set(line.genes):
                strat = False
                return lines

    def sg_ks(self, ksfile, reflines, key='ks', max_missing=0, fout=sys.stdout, **kargs):
        d_ks = KaKsParser(ksfile).to_dict(key=key)
        for sp, lines, idx in self.parse_by_species():
            for ref, line in zip(reflines, lines):
                refg = ref.genes[0]
                if refg is None:
                    continue
                if line.missing_rate > max_missing:
                    continue
                for i, gene in enumerate(line.genes):
                    pair = (refg, gene)
                    if pair not in d_ks:
                        continue
                    ks = d_ks[pair]
                    if ks is None or ks < 0:
                        continue
                    try:
                        sg = self.idmap[idx[i]]
                    except:
                        sg = 'sg{}'.format(i)
                    line = [sg, ks, gene, sp]
                    line = list(map(str, line))
                    print('\t'.join(line), file=fout)

    def genetrees(self, pep, cds=None, outdir='genetrees', genetrees='sg.genetrees',
                  prefix=None, alignments='sg.alignments', max_missing=0.5, ncpu=50,
                  tree_from='cds', nbin=1, **kargs):
        # tree_from: 'cds'(默认, pal2nal 出密码子比对建树) / 'pep'(只用蛋白比对建树, 跳过 CDS)
        use_pep = str(tree_from).lower() == 'pep'
        if use_pep:
            cds = None
        if prefix:
            genetrees = f'{prefix}.genetrees'
            alignments = f'{prefix}.alignments'
        self.trimal_opts, self.iqtree_opts = '-gappyout', '-mset GTR'
        self.iqtree_opts = '-mset GTR' if tree_from=='cds' else '-mset JTT'
        mafft_template = '. ~/.bashrc; mafft --auto {} > {} 2> /dev/null'
        pal2nal_template = 'pal2nal.pl -output fasta {} {} > {}'
        trimal_template = 'trimal %s -in {} -out {} > /dev/null' % (
            self.trimal_opts, )
        iqtree_template = 'iqtree2 -redo -s {} %s -B 1000 -nt 1 {} > /dev/null' % (
            self.iqtree_opts, )

        mkdirs(outdir)
        self.tmpdir = outdir
        d_idmap = {}
        d_pep = seq2dict(pep)
        d_cds = seq2dict(cds) if cds else {}
        logger.info('Loaded {} pep, {} cds sequences'.format(
            len(d_pep), len(d_cds)))
        cdsTreefiles, cdsAlnfiles = [], []
        pepTreefiles, pepAlnfiles = [], []      # tree_from=pep 时用
        cmd_list = []
        for i, line in self.indexed():
            genes = [g for g in line.genes if g is not None]
            if len(genes) < 4:
                continue
            if line.missing_rate > max_missing:
                continue
            ogid = ogid_name(i)
            pepSeq = '{}/{}.pep'.format(self.tmpdir, ogid)
            cdsSeq = '{}/{}.cds'.format(self.tmpdir, ogid)
            f_pep = open(pepSeq, 'w')
            f_cds = open(cdsSeq, 'w') if not use_pep else None
            for gene, colname in zip(line.genes, self.colnames):
                if gene is None:
                    continue
                rc = d_pep[gene]
                xid = colname + '.' + gene
                rc.id = format_id_for_iqtree(xid)
                d_idmap[rc.id] = colname
                SeqIO.write(rc, f_pep, 'fasta')
                if not use_pep:
                    rc = d_cds[gene]
                    rc.id = format_id_for_iqtree(xid)
                    SeqIO.write(rc, f_cds, 'fasta')
            f_pep.close()
            if f_cds:
                f_cds.close()
            pepAln = pepSeq + '.aln'
            cdsAln = cdsSeq + '.aln'
            pepTrim = pepAln + '.trimal'
            cdsTrim = cdsAln + '.trimal'
            pepTreefile = pepTrim + '.treefile'
            cdsTreefile = cdsTrim + '.treefile'
            treefile = pepTreefile if use_pep else cdsTreefile
            cmd = '[ ! -s {} ]'.format(treefile)
            cmds = [cmd]
            cmd = mafft_template.format(pepSeq, pepAln)
            cmds += [cmd]
            iqtree_opts0 = ''  # ' -o {} '.format(root) if root else ''
            pep = True
            iqtree_opts = iqtree_opts0
            if use_pep:
                cmd = trimal_template.format(pepAln, pepTrim)
                cmds += [cmd]
                cmd = iqtree_template.format(pepTrim, iqtree_opts)
                cmds += [cmd]
                pepTreefiles += [pepTreefile]
                pepAlnfiles += [pepTrim]
            else:
                cmd = pal2nal_template.format(pepAln, cdsSeq, cdsAln)
                cmds += [cmd]
                cmd = trimal_template.format(cdsAln, cdsTrim)
                cmds += [cmd]
                cmd = iqtree_template.format(cdsTrim, iqtree_opts)
                cmds += [cmd]
                cdsTreefiles += [cdsTreefile]
                cdsAlnfiles += [cdsTrim]
            cmds = ' && '.join(cmds)
            cmd_list += [cmds]

        used_alns = pepAlnfiles if use_pep else cdsAlnfiles
        used_trees = pepTreefiles if use_pep else cdsTreefiles
        logger.info('Filtered {} total SGs -> {} kept (min_genes>=4, max_missing<={}; tree_from={})'.format(
            i, len(used_alns), max_missing, 'pep' if use_pep else 'cds'))
        cmd_file = '{}/{}.cmds.list'.format(self.tmpdir, 'pep' if use_pep else 'cds')
        run_job(cmd_file, cmd_list=cmd_list, tc_tasks=ncpu, by_bin=nbin,
                fail_exit=False)
        treefiles = used_trees
        ColinearGroups().cat_genetrees(treefiles, genetrees, idmap=d_idmap,
                                       plain=False, format_confidence='%d')
        with open(alignments, 'w') as fout:
            catAln(used_alns, fout, idmap=d_idmap)


    def chrsplit(self, gff, refsp, tmpdir=None, prefix=None, **kargs):
        '''按染色体合并 genetrees 的产物（每染色体一套，格式与 genetrees 一致）。

        gff    : all_species_gene.gff —— 第 1 列取染色体（原样），第 2 列是基因 id（形如 <refsp>|<gene>）
        refsp  : 参考物种（矩阵行基因所属物种）；只在日志里出现，并作为 anchor 的默认值
        anchor : 染色体归属取哪一列的基因，默认 = refsp；矩阵锚定列是别的物种时显式传（例 anchor=P_MK）
        tmpdir : genetrees 的中间目录（含 XG<i>.cds.aln.trimal[.treefile]，文件名自带 SG id）；
                 缺省用 {prefix}.tmp，没有 prefix 时用 ./tmp
        **矩阵/colnames 必须与那次 genetrees 用的完全一致**（通常是 <ref>-appended.alignment.csv
        + <ref>-appended.rename.list）；否则 idmap 与文件里的 id 对不上，会静默产出错文件（已加校验）
        prefix : 输出前缀 -> {prefix}.<chrom>.genetrees + {prefix}.<chrom>.alignments
        只做拆分/合并：复用 genetrees 里同一套 cat_genetrees / catAln。
        '''
        tmpdir = tmpdir or ('{}.tmp'.format(prefix) if prefix else 'tmp')
        d_gl = Gff(gff).get_genes()      # 复用现成 GFF 解析类（GffLine: .chrom/.gene/.species）
        d_chrom = {g: gl.chrom for g, gl in d_gl.items()}
        logger.info('chrsplit: {} genes with chromosome; refsp={} (仅用于记录)'.format(len(d_chrom), refsp))
        if not d_chrom:
            raise ValueError('no genes parsed from {} (第 2 列应为基因 id)'.format(gff))

        # 不套任何过滤：tmp 里有哪些 SG 的文件就合并哪些（max_missing 是 genetrees 的事）
        # 文件名按 genetrees 自己的命名规则用行号构造（ogid_name），不 glob、不猜前缀/后缀；
        # pep 与 cds 两种模式的中间件后缀不同，哪个存在用哪个
        # 锚定物种：染色体归属取该列基因（默认 = 位置参数 refsp；矩阵的锚定列不是它时要显式传 anchor=）
        anchor = kargs.get('anchor', refsp)
        if anchor not in self.colnames:
            raise ValueError(
                'chrsplit: anchor={!r} 不是矩阵的列名（列名有：{}）；'
                '染色体归属要取锚定物种那一列，例如 anchor=P_MK'.format(
                    anchor, ', '.join(self.colnames[:8]) + (' ...' if len(self.colnames) > 8 else '')))
        n_noanchor = 0
        d_sub, d_idmap, n_skip = {}, {}, 0
        for i, line in self.indexed():
            stem = '{}/{}'.format(tmpdir, ogid_name(i))
            al = next((stem + '.' + m + '.aln.trimal' for m in ('pep', 'cds')
                       if test_s(stem + '.' + m + '.aln.trimal')), None)
            if al is None or not test_s(al + '.treefile'):
                n_skip += 1
                continue
            tf = al + '.treefile'
            genes = [(g, cn) for g, cn in zip(line.genes, self.colnames) if g is not None]
            # 染色体归属取「锚定物种」那一列的基因（默认 P_MK）；先前是"行里第一个能查到的基因"，
            # 缺锚定基因的行会静默退到别的物种、把 SG 分到错的染色体
            refgene = next((g for g, cn in genes if cn == anchor and g in d_chrom), None)
            if refgene is None:
                n_noanchor += 1
                continue
            chrom = d_chrom[refgene]
            d_sub.setdefault(chrom, ([], []))
            d_sub[chrom][0].append(tf)
            d_sub[chrom][1].append(al)
            for g, cn in genes:
                d_idmap[format_id_for_iqtree(cn + '.' + g)] = cn
        # 响亮校验：idmap 必须能命中文件里的 id（否则是 colnames 给错/没给）
        _probe = [al for al in ('{}/{}'.format(tmpdir, ogid_name(i)) + '.' + m + '.aln.trimal'
                                for i, _ in list(self.indexed())[:1] for m in ('pep', 'cds'))
                  if test_s(al)][:1]
        if _probe:
            _ids = [rc.id for rc in SeqIO.parse(_probe[0], 'fasta')]
            _hit = sum(1 for x in _ids if x in d_idmap)
            if _ids and _hit == 0:
                raise ValueError(
                    'idmap 与 {} 的 id 全不匹配（检查 colnames= 是否给了正确的列名表）：'
                    ' 文件例 {} / idmap 例 {}'.format(_probe[0], _ids[0], list(d_idmap)[:1]))
            logger.info('chrsplit idmap check: {}/{} ids matched in {}'.format(
                _hit, len(_ids), os.path.basename(_probe[0])))
        if not prefix:
            raise ValueError('chrsplit needs prefix= (输出前缀)')
        for chrom, (tfs, als) in sorted(d_sub.items()):
            outg = '{}.{}.genetrees'.format(prefix, chrom)
            outa = '{}.{}.alignments'.format(prefix, chrom)
            ColinearGroups().cat_genetrees(tfs, outg, idmap=d_idmap,
                                           plain=False, format_confidence='%d')
            with open(outa, 'w') as fout:      # supermatrix，与 genetrees 的同名产物同格式
                catAln(als, fout, idmap=d_idmap)
            logger.info('chrsplit {}: {} SGs -> {} + {}'.format(chrom, len(tfs), outg, outa))
        logger.info('chrsplit done: {} chromosomes, {} SGs skipped'.format(
            len(d_sub), n_skip, n_noanchor, anchor))


    def swapcols(self, gff, chroms, col1, col2, out=None, anchor='P_MK', **kargs):
        '''按染色体把两列的基因互换，写出【新】矩阵（原文件不动）。

        gff    : all_species_gene.gff（第 1 列染色体，第 2 列基因）
        chroms : 逗号分隔的染色体名，如 Pr2,Pr4
        col1/2 : 要互换的两个列名（须在 colnames 里）
        out    : 输出 csv 路径（必填）
        anchor : 行归属用的锚定物种列名，默认 P_MK（不能取"行里第一个能查到的基因"）
        '''
        d_chrom = {g: gl.chrom for g, gl in Gff(gff).get_genes().items()}
        if not self.colnames:
            raise ValueError('swapcols: 没有解析到列名（colnames= 没给对）')
        try:
            i1, i2 = self.colnames.index(col1), self.colnames.index(col2)
        except ValueError:
            raise ValueError('swapcols: 列名 {!r}/{!r} 不在 colnames 里；解析到的是: {}'.format(
                col1, col2, self.colnames))
        if anchor not in self.colnames:
            raise ValueError('swapcols: 锚定列 {!r} 不在 colnames 里；解析到的是: {}'.format(
                anchor, self.colnames))
        ia = self.colnames.index(anchor)
        if not out:
            raise ValueError('swapcols: 需要 out=<输出 csv 路径>')
        chroms = set(x for x in chroms.split(',') if x)
        n_hit = n_swap = n_noanchor = 0
        fout = open(out, 'w')
        for raw in open(self.alignment):
            line = raw.rstrip('\n')
            if not line:
                continue
            head, tab, tail = line.partition('\t')   # head = 逗号列表；tail 原样保留
            genes = head.split(',')
            if len(genes) <= max(i1, i2):
                fout.write(raw)
                continue
            ga = genes[ia] or None                    # 锚定物种那一列的基因
            if ga is None:
                n_noanchor += 1
            if ga is not None and d_chrom.get(ga) in chroms:
                n_hit += 1
                genes[i1], genes[i2] = genes[i2], genes[i1]
                n_swap += 1
                fout.write(','.join(genes) + (tab + tail if tab else '') + '\n')
            else:
                fout.write(raw)
        fout.close()
        logger.info('swapcols: {} 命中 {} 行 / 对调 {} 行 / 锚定({})缺失 {} 行 -> {}'.format(
            ','.join(sorted(chroms)), n_hit, n_swap, anchor, n_noanchor, out))
        return n_swap


    def _log_fill_rate(self, d_fill, title='fill rate by species (filled cells / usable rows x copies)'):
        """统一的填充率打印（baitmap 与 orthomap 共用同一格式）。

        d_fill: OrderedDict {sample: (nrow, {copy: filled})}
                nrow = 该样本可用行数（分母按行算，格数 = nrow × 拷贝数）
        """
        hdr = '  {:<32}{:>8}{:>8}{:>8}   {}'
        logger.info(title)
        logger.info(hdr.format('species', 'filled', 'target', 'pct', 'per copy'))
        t_fill = t_tgt = 0
        for sp, (nrow, per) in d_fill.items():
            tgt = nrow * len(per)
            got = sum(per.values())
            t_fill += got
            t_tgt += tgt
            logger.info(hdr.format(
                sp, got, tgt, '{:.1f}%'.format(100.0 * got / tgt if tgt else 0.0),
                ' '.join('{} {}/{}'.format(c, n, nrow) for c, n in sorted(per.items()))))
        logger.info(hdr.format('TOTAL', t_fill, t_tgt,
                               '{:.1f}%'.format(100.0 * t_fill / t_tgt if t_tgt else 0.0), ''))

    def baitmap(self, seqfile, sample, prefix=None, fout=None, **kargs):
        '''Append assembled sequences as a set of new columns (one per copy).

        seqfile: HybPiper retrieve output. Sequence id = '{sample}-{colnum}_XG{row}',
        the bait id written by compmap: colnum = column number in the colnames
        file, row = alignment row number (same XG numbering as genetrees).
        New column '{sample}_{copy}' takes that sequence at row 'row' of column
        'colnum'; unmatched rows get '.'.
        prefix: output prefix -> {prefix}.alignment.csv + {prefix}.rename.list
        (default: csv to stdout, no rename.list).'''
        from Bio import SeqIO
        import re
        copy_sep = kargs.pop('copy_sep', '_')
        # fill_ref=<ref>：分母只算该 ref 自己拷贝列都非空的行（与 orthomap 的 fill rate 同口径）。
        # 不给则用整张矩阵的全部行作分母（NaN 时百分数会显得很低，属"全矩阵口径"，不是异常）。
        fill_ref = kargs.pop('fill_ref', None)
        lines = list(self)
        pat = re.compile(r'^(\d+)_XG(\d+)$')
        d_copy = {}  # copy -> {row_index: seq id}
        nseq = 0
        for rc in SeqIO.parse(seqfile, 'fasta'):
            # id = '{sample}-{colnum}_XG{row}' (the HybPiper gene directory name)
            # HybPiper 的基因目录名 = <prefix>-<col>_XG<row>，取最后一个 '-' 之后的部分
            # （prefix 可以带 ref/模式后缀，如 Neesia_sp.Durio_zibethinus.all-18_XG2661）
            if not rc.id.startswith(sample):
                logger.warning('{}: id {} 不以样本名 {} 开头，仍按最后一个 - 解析'.format(
                    seqfile, rc.id, sample))
            gname = rc.id.rsplit('-', 1)[-1]
            m = pat.match(gname)
            if m is None:
                logger.warning('{}: unexpected id {}, skipped'.format(seqfile, rc.id))
                continue
            col, row = int(m.group(1)), int(m.group(2))
            if not 1 <= col <= len(self.colnames) or not 1 <= row <= len(lines):
                logger.warning('{}: {} out of range, skipped'.format(seqfile, rc.id))
                continue
            if lines[row - 1].genes[col - 1] is None:
                logger.warning('{}: {} points to an empty cell, skipped'.format(seqfile, rc.id))
                continue
            copy = self.colnames[col - 1].rsplit(copy_sep, 1)[-1]
            d_copy.setdefault(copy, {})
            if row - 1 in d_copy[copy]:
                logger.warning('{}: duplicate copy {} at row {}, keep first'.format(
                    seqfile, copy, row - 1))
                continue
            d_copy[copy][row - 1] = rc.id  # full seq id, written into the new cell
            nseq += 1
        if not d_copy:
            raise ValueError('No sequences matched reference cells in {}'.format(seqfile))
        logger.info('Loaded {} seqs, copies: {}'.format(nseq,
            {c: len(g) for c, g in sorted(d_copy.items())}))
        if fill_ref:
            _ridx = [i for i, cn in enumerate(self.colnames)
                     if cn == fill_ref or cn.startswith(fill_ref + copy_sep)]
            _nrow = sum(1 for ln in lines
                        if all(ln.genes[i] is not None for i in _ridx)) if _ridx else len(lines)
            _title = ('fill rate of {} (filled cells / usable rows of ref {} x copies)'
                      .format(sample, fill_ref))
        else:
            _nrow = len(lines)
            _title = ('fill rate of {} (filled cells / ALL {} matrix rows x copies；'
                      '传 fill_ref=<ref> 可按该 ref 可用行口径)'.format(sample, len(lines)))
        self._log_fill_rate(
            OrderedDict([(sample, (_nrow,
                                   {c: len(g) for c, g in sorted(d_copy.items())}))]), title=_title)
        # output: new columns {sample}_{copy} appended after the reference columns
        if prefix:
            fout = open('{}.alignment.csv'.format(prefix), 'w')
            f_colnames = open('{}.rename.list'.format(prefix), 'w')
        elif fout is None:
            fout = sys.stdout
            f_colnames = None
        else:
            f_colnames = None
        copies = sorted(d_copy)
        newcols = ['{}_{}'.format(sample, c) for c in copies]
        if f_colnames is not None:
            for i, cn in enumerate(self.colnames):
                print('{}\t{}'.format(i + 1, cn), file=f_colnames)
            for j, cn in enumerate(newcols):
                print('{}\t{}'.format(len(self.colnames) + j + 1, cn), file=f_colnames)
            f_colnames.close()
        for li, line in enumerate(lines):
            genes = list(line.genes)
            for c in copies:
                seqid = d_copy[c].get(li)
                genes.append(seqid if seqid else None)
            cells = [g if g is not None else '.' for g in genes]
            print(','.join(cells), file=fout)
        if prefix:
            fout.close()
            logger.info('Written {}.alignment.csv and {}.rename.list'.format(prefix, prefix))
    def orthomap(self, orthologs, design=None, out=None, prefix=None, **kargs):
        '''Fill sample columns of an alignment matrix from orthology assignments.

        Unlike compmap (reads -> competitive mapping -> HybPiper assembly), the
        sample sequences already exist: this only decides, for every reference
        gene row and every sample, which sample gene goes into the matrix cell.
        Output is the same alignment csv + rename.list format, so genetrees and
        the tree pipeline take it without any change.

        design : 3-column TSV (<acc> <species id> <ref>), i.e. species.design.
                 Only the rows whose 3rd column == ref are used, and only the
                 species that have NO column in the matrix yet are added (new
                 species only; existing columns are never touched).
        ref    : ref species of this matrix [required] -- one matrix = one ref,
                 while the design lists the samples of every ref.
        out    : output csv (default <alignment>-orthomap.csv)
        prefix : prefix of the side outputs (default = out without .csv)

        Rules (user-defined, 2026-11-14):
          * every sample gets as many columns as its ref has copy columns
            (ref has _Dh/_Dr -> each sample gets _Dh/_Dr)
          * orthology pairs go into an undirected graph (edge weight = number of
            ortholog groups the pair appears in; in practice almost always 1)
          * assignment is COMPETITIVE (2026-11-15): every sample gene competes
            for the cells of all ref genes it is orthologous to; the highest
            weight wins, ties are broken by gene id (deterministic)
          * one sample gene occupies at most one cell and one cell holds at most
            one gene -- this replaces the old "discard any component that mixes
            ref columns" rule, which threw away the majority of the genes
          * all_genes=0 (default) only uses rows where EVERY ref copy column is
            present, like compmap; all_genes=1 uses all rows
        '''
        import glob
        import networkx as nx
        from .OrthoFinder import OrthoFinder as _OF
        if design is None:
            raise ValueError('orthomap: need design=<species.design>')
        # ---- design: ref -> [samples]
        d_samples = OrderedDict()
        for line in open(design):
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            tmp = line.rstrip('\n').split('\t')
            if len(tmp) < 3:
                continue
            sp, rf = tmp[1].strip(), tmp[2].strip()
            if not sp or not rf:
                continue
            d_samples.setdefault(rf, [])
            if sp not in d_samples[rf]:
                d_samples[rf].append(sp)
        if not d_samples:
            raise ValueError('orthomap: no 3-column row in design {}'.format(design))
        # ---- ref = design ref that is also in the orthology results AND has a
        #      column in this matrix (the only species triple that can be meant);
        #      ref= only overrides it
        of_sps = set()
        for d in glob.glob('{}/Orthologues/*'.format(orthologs)):
            b = os.path.basename(d)
            if os.path.isdir(d) and b.startswith('Orthologues_'):
                of_sps.add(b[len('Orthologues_'):])
            elif b.endswith('.tsv'):
                of_sps.add(b[:-4])
        if not of_sps:
            raise ValueError('orthomap: no Orthologues/ in {}; not an OrthoFinder '
                             'results directory'.format(orthologs))
        # ---- alias：OrthoFinder 结果里的物种名 ≠ 矩阵里的物种名（core 建库时改名、矩阵没跟），
        #      写成 alias='结果名=矩阵名[, ...]'；只影响取文件和基因前缀，不改产物列名
        alias = kargs.pop('alias', None)
        res2canon = {}
        if alias:
            items = alias.split(',') if isinstance(alias, str) else list(alias)
            for item in items:
                a, _sep, b = str(item).partition('=')
                if not b.strip():
                    raise ValueError('orthomap: alias 要写成 结果名=矩阵名: {}'.format(item))
                res2canon[a.strip()] = b.strip()
            of_sps |= set(res2canon.values())
            logger.info('orthomap: alias {}'.format(
                ', '.join('{} -> {}'.format(k, v) for k, v in res2canon.items())))
        canon2res = {v: k for k, v in res2canon.items()}

        def _canon(g):
            p, sep, body = g.partition('|')
            return res2canon[p] + sep + body if (sep and p in res2canon) else g
        # ---- refs：design 第 3 列里同时"在 OrthoFinder 结果里"且"矩阵里有列"的物种，可多个
        #      （一次运行把所有 ref 的样本都加上去；ref= 可显式限定，逗号或空格分隔）
        ref_given = kargs.pop('ref', None)
        if ref_given:
            refs = [x for x in str(ref_given).replace(',', ' ').split() if x]
            miss = [r for r in refs if r not in d_samples]
            if miss:
                raise ValueError('orthomap: ref {} has no row in design {}'.format(
                    ', '.join(miss), design))
        else:
            refs = [rf for rf in d_samples
                    if rf in of_sps
                    and [c for c in self.colnames
                         if c == rf or c.startswith(rf + '_')]]
            if not refs:
                raise ValueError(
                    'orthomap: none of the design refs ({}) is in {} and has a column '
                    'in {}'.format(', '.join(list(d_samples)[:5]), orthologs, self.alignment))
            logger.info('orthomap: refs inferred from design+results+matrix: {}'.format(
                ', '.join(refs)))
        # ---- only NEW species: skip those that already have a column
        def cols_of(sp):
            return [c for c in self.colnames
                    if c == sp or (c.startswith(sp + '_')
                                   and '_' not in c[len(sp) + 1:])]
        def _uniq(seq):
            seen, out = set(), []
            for x in seq:
                if x not in seen:
                    seen.add(x); out.append(x)
            return out
        absent = _uniq(sp for rf in refs for sp in d_samples[rf] if sp not in of_sps)
        if absent:
            logger.info('orthomap: {} samples of refs ({}) are not in {} -> skipped: {}'
                        .format(len(absent), ', '.join(refs), orthologs,
                                ' '.join(absent[:6]) + (' ...' if len(absent) > 6 else '')))
        new_samples = _uniq(sp for rf in refs for sp in d_samples[rf]
                            if sp in of_sps and not cols_of(sp))
        skipped = _uniq(sp for rf in refs for sp in d_samples[rf] if cols_of(sp))
        if skipped:
            logger.info('orthomap: {} samples already have columns -> untouched: {}'
                        .format(len(skipped), ' '.join(skipped[:6])
                                + (' ...' if len(skipped) > 6 else '')))
        if not new_samples:
            raise ValueError('orthomap: nothing to add for refs ({}): every sample that '
                             'is in {} already has a column in {}'.format(
                                 ', '.join(refs), orthologs, self.alignment))
        # ---- ref copy columns
        d_refid, d_cols = {}, {}
        for rf in refs:
            cands = [c for c in self.colnames if c == rf or c.startswith(rf + '_')]
            if not cands:
                continue
            # column == ref means a single copy ('1'); otherwise the copy is the
            # last '_' token and the matrix id is what precedes it
            parsed = []
            for i, c in enumerate(self.colnames):
                if c not in cands:
                    continue
                if c == rf:
                    parsed.append((i, c, rf, '1'))
                else:
                    rid = c.rsplit('_', 1)[0]
                    parsed.append((i, c, rid, c[len(rid):].lstrip('_') or '1'))
            refid = Counter(x[2] for x in parsed).most_common(1)[0][0]
            cols = [(i, c, copy) for i, c, rid, copy in parsed if rid == refid]
            if cols:
                d_refid[rf], d_cols[rf] = refid, cols
        if not d_cols:
            raise ValueError('orthomap: none of the design refs ({}) has a column in '
                             '{}; columns are {}'.format(', '.join(list(d_samples)[:5]),
                                                         self.alignment, self.colnames))
        all_genes = kargs.pop('all_genes', 0)
        all_genes = str(all_genes).lower() not in ('0', 'false', 'no', '')
        rows = list(self.indexed())
        # ---- 每个 ref 的"可用行"各算各的：all_genes=0 时只认"该 ref 自己的拷贝列都非空"
        #      （多个 ref 各有自己的完全保留家族，不能取交集）
        d_ref, d_gene_row, d_keep = {}, {}, {}
        for rf in d_cols:
            cols_rf = [(i, cn, copy) for i, cn, copy in d_cols[rf]]
            n_new_rf = len([sp for sp in new_samples if sp in d_samples[rf]])
            n_keep = 0
            for r, line in rows:
                if not all_genes and not all(line.genes[i] is not None
                                             for i, cn, copy in cols_rf):
                    continue
                n_keep += 1
                for i, cn, copy in cols_rf:
                    g = line.genes[i]
                    if g is None:
                        continue
                    d_ref.setdefault(g, set()).add(cn)
                    d_gene_row.setdefault(g, (r, cn, copy, rf))
            d_keep[rf] = n_keep
            logger.info('orthomap: ref {} = matrix id {}, copies {}, {} new samples; '
                        'all_genes={} -> {} of {} rows usable'.format(
                            rf, d_refid[rf], [c for _, _, c in d_cols[rf]], n_new_rf,
                            int(all_genes), n_keep, len(rows)))
        logger.info('orthomap: {} ref genes over {} refs'.format(len(d_ref), len(d_cols)))
        bad = [g for g in d_ref if '|' not in g]
        if bad:
            raise ValueError(
                'orthomap: ref column genes do not look like "Species|gene" '
                '(e.g. {}); cannot align them with ortholog ids'.format(bad[0]))
        # ---- orthology graph over {refs} + {samples} (sample-sample edges kept so
        #      that ref copies joined through a sample gene are still visible)
        # 只建 sample↔ref 的边：ref↔ref / sample↔sample 在竞争分配里用不到（候选只取
        # "样本基因—ref 基因"的直接边），白建会吃几倍内存。同时只读 wanted 物种的文件与行。
        wanted = set(d_cols) | set(new_samples)
        rset, sset = set(d_cols), set(new_samples)
        xo = _OF(orthologs)
        # 物种对 = 每个新样本与它自己的 ref（配好对交给最底层，只解析这些对）；
        # 取文件用结果里的名字（alias），分配仍用矩阵里的名字
        pair_list = [(rf, sp) for rf in d_cols for sp in d_samples[rf] if sp in new_samples]
        parse_pairs = [(canon2res.get(rf, rf), canon2res.get(sp, sp)) for rf, sp in pair_list]
        orthoFiles, _allowed = xo.orthologues_files(
            sps=sorted({x for p in parse_pairs for x in p}))
        G = nx.Graph()
        n_pair = n_row = 0
        for _og, _partner, genes1, genes2 in xo.iter_ortholog_rows(orthoFiles, pairs=parse_pairs):
            n_row += 1
            if res2canon:      # 基因前缀按 alias 改回矩阵里的物种名
                genes1 = [_canon(g) for g in genes1]
                genes2 = [_canon(g) for g in genes2]
            g1r = [g for g in genes1 if g.split('|', 1)[0] in rset]
            g2r = [g for g in genes2 if g.split('|', 1)[0] in rset]
            g1s = [g for g in genes1 if g.split('|', 1)[0] in sset]
            g2s = [g for g in genes2 if g.split('|', 1)[0] in sset]
            for a in g1s:
                for b in g2r:
                    n_pair += 1
                    if G.has_edge(a, b):
                        G[a][b]['w'] += 1
                    else:
                        G.add_edge(a, b, w=1)
            for a in g1r:
                for b in g2s:
                    n_pair += 1
                    if G.has_edge(a, b):
                        G[a][b]['w'] += 1
                    else:
                        G.add_edge(a, b, w=1)
        logger.info('orthomap: read {} files / {} rows -> {} sample-ref pairs, '
                    '{} nodes in the graph'.format(len(orthoFiles), n_row, n_pair,
                                                   G.number_of_nodes()))
        if n_pair == 0:
            raise ValueError('orthomap: no ortholog pair among the design refs ({}) '
                             'and their samples; check that design ids match the '
                             'species names in {}'.format(', '.join(d_cols), orthologs))
        # ---- 竞争性分配（2026-11-15 起，取代"混拷贝列的分量整块弃用"）：
        #   每个样本基因在它连到的所有 ref 基因里竞争，权重高者先占格子；
        #   一个样本基因只进一个格子，一个格子只放一个基因（跨拷贝列同样竞争）。
        #   这样冲突不再一律丢弃，而是让"最强的直系同源关系"赢。
        sample_set = set(new_samples)
        # 每个样本只跟"它自己的 ref"竞争（跨 ref 的直系同源边在别的拷贝列里没有格子）
        ref_of = {sp: rf for rf in d_cols for sp in d_samples[rf] if sp in sample_set}
        cand = []
        for comp in nx.connected_components(G):
            ref_nodes = [n for n in comp if n in d_ref]
            if not ref_nodes:
                continue
            for n in comp:
                sp = n.split('|', 1)[0]
                if sp not in sample_set:
                    continue
                myref = ref_of.get(sp)
                for rg in ref_nodes:
                    if d_gene_row[rg][3] != myref:
                        continue
                    if G.has_edge(n, rg):
                        cand.append((G[n][rg]['w'], n, rg))
        # ---- 分配质量分类（按样本基因的候选集）：unique=唯一候选（高质）；
        #      same=多候选但都在同一拷贝列；conflict=候选跨 ≥2 个拷贝列（真冲突）
        d_cand_gene = {}
        for w, n, rg in cand:
            d_cand_gene.setdefault(n, []).append((w, d_gene_row[rg][1]))
        d_kind = {}
        for g, cl in d_cand_gene.items():
            cols = {cn for _, cn in cl}
            if len(cl) == 1:
                d_kind[g] = 'unique'
            elif len(cols) > 1:
                d_kind[g] = 'conflict'
            else:
                d_kind[g] = 'same'
        # 权重相同（实测几乎全是 1）时【随机】决定谁先抢 —— 原先按 ref 基因 id 字典序，
        # 会系统性偏向某个拷贝列（实测 R:H = 1.78:1，R 的 scaffold 编号更靠前）。
        # 平手键 = 由 (seed, 样本基因, ref 基因) 派生的伪随机数，**与遍历顺序无关**：
        # 同样的候选集必定得到同样的分配（换边集实现不会改变结果）；换 seed 可做随机性检验。
        import random
        import hashlib
        seed = int(kargs.pop('seed', 0))

        def _tie_key(n, rg):
            h = hashlib.md5('{}\x00{}\x00{}'.format(seed, n, rg).encode()).hexdigest()
            return int(h[:15], 16)
        cand = [(w, n, rg, _tie_key(n, rg)) for w, n, rg in cand]
        cand.sort(key=lambda x: (-x[0], x[3], x[1], x[2]))
        logger.info('orthomap: competition ties broken by md5(seed, gene pair) (seed={})'.format(seed))
        d_new = OrderedDict()      # (sample, copy) -> {row: cell id}
        # 只给"该 ref 下的新样本"建拷贝格（多 ref 时不能把别的 ref 的拷贝名摊到它头上）
        for rf in d_cols:
            for sp in new_samples:
                if sp not in d_samples[rf]:
                    continue
                for i, cn, copy in d_cols[rf]:
                    d_new.setdefault((sp, copy), {})
        used_gene, occupied, log_rows = set(), set(), []
        d_stat = {}       # species -> Counter(kind)
        d_conftie = {}    # species -> 冲突里靠随机平手的个数
        n_lost_gene = n_lost_cell = 0
        for w, sgene, rgene, _ in cand:
            sp = sgene.split('|', 1)[0]
            r, cn, copy, rf = d_gene_row[rgene]
            if sgene in used_gene:
                n_lost_gene += 1
                log_rows.append((r, rf, cn, copy, rgene, sp, sgene, w, 1, 0, 'gene_taken',
                                 d_kind.get(sgene, 'unique')))
                continue
            if (sp, copy, r) in occupied:
                n_lost_cell += 1
                log_rows.append((r, rf, cn, copy, rgene, sp, sgene, w, 1, 0, 'cell_taken',
                                 d_kind.get(sgene, 'unique')))
                continue
            used_gene.add(sgene)
            occupied.add((sp, copy, r))
            # cell id: HybPiper 样本用原始 id（'<sample>.<ref>-...'）；
            # 注释型 id 保留完整 'Species|gene'（两者都与 pep 头一致）
            rest = sgene[len(sp) + 1:] if sgene.startswith(sp + '|') else None
            cell = rest if (rest and rest.startswith(sp + '.')) else sgene
            d_new[(sp, copy)][r] = cell
            kind = d_kind.get(sgene, 'unique')
            d_stat.setdefault(sp, Counter())[kind] += 1
            if kind == 'conflict':
                cl = d_cand_gene[sgene]
                wmax = max(x[0] for x in cl)
                if sum(1 for x in cl if x[0] == wmax) > 1:
                    d_conftie[sp] = d_conftie.get(sp, 0) + 1
            log_rows.append((r, rf, cn, copy, rgene, sp, cell, w, 0, 0, 'assigned', kind))
        logger.info('orthomap: competitive assignment -> {} cells filled, '
                    '{} links lost (gene already used {} / cell already taken {})'.format(
                        len(occupied), n_lost_gene + n_lost_cell, n_lost_gene, n_lost_cell))
        n_filled = sum(len(v) for v in d_new.values())
        if n_filled == 0:
            raise ValueError('orthomap: nothing assigned; check design ids / matrix')
        # ---- 按物种汇报分配质量
        logger.info('orthomap: assignment quality by species '
                    '(assigned / unique-hq / same-col / cross-col-conflict)')
        hdr = '  {:<32}{:>9}{:>16}{:>16}{:>20}'
        logger.info(hdr.format('species', 'assigned', 'unique(高质)', 'same-col', 'conflict(跨列)'))
        t = Counter()
        t_conftie = 0
        for sp in new_samples:
            c = d_stat.get(sp)
            if not c:
                logger.info(hdr.format(sp, 0, '-', '-', '-'))
                continue
            tot = sum(c.values())
            t.update(c)
            t_conftie += d_conftie.get(sp, 0)
            logger.info(hdr.format(
                sp, tot,
                '{:>6} ({:>4.1f}%)'.format(c['unique'], 100.0 * c['unique'] / tot),
                '{:>6} ({:>4.1f}%)'.format(c['same'], 100.0 * c['same'] / tot),
                '{:>7} ({:>4.1f}%)'.format(c['conflict'], 100.0 * c['conflict'] / tot)))
        tot = sum(t.values())
        if tot:
            logger.info(hdr.format(
                'TOTAL', tot,
                '{:>6} ({:>4.1f}%)'.format(t['unique'], 100.0 * t['unique'] / tot),
                '{:>6} ({:>4.1f}%)'.format(t['same'], 100.0 * t['same'] / tot),
                '{:>7} ({:>4.1f}%)'.format(t['conflict'], 100.0 * t['conflict'] / tot)))
            logger.info('  conflict 中靠随机平手的: {} ({:.1f}% of conflict, {:.1f}% of assigned)'
                        .format(t_conftie, 100.0 * t_conftie / max(t['conflict'], 1), 100.0 * t_conftie / tot))
        # ---- 填充率（每样本：已填格子 / (该 ref 可用行 × 该 ref 拷贝数)），与 baitmap 同一打印格式
        d_fill = OrderedDict()
        for _sp in new_samples:
            _rf = ref_of.get(_sp)
            _copies = [c for _, _, c in d_cols.get(_rf, [])]
            d_fill[_sp] = (d_keep.get(_rf, len(rows)),
                           {c: len(d_new.get((_sp, c), {})) for c in _copies})
        self._log_fill_rate(d_fill)

        # ---- write matrix (original columns kept; sample columns appended, or
        #      rewritten in place when the name already exists)
        if out is None:
            out = re.sub(r'\.csv$', '', self.alignment) + '-orthomap.csv'
        if prefix is None:
            prefix = re.sub(r'\.csv$', '', out)
        names = list(self.colnames)
        d_idx = {n: k for k, n in enumerate(names)}
        d_newcol = OrderedDict()
        for (sp, copy) in d_new:
            nm = '{}_{}'.format(sp, copy)
            # new species only: a name clash means the species is not new -> bug
            if nm in d_idx:
                raise ValueError('orthomap: column {} already exists; orthomap only '
                                 'adds new species (never overwrites)'.format(nm))
            d_idx[nm] = len(names)
            names.append(nm)
            d_newcol[d_idx[nm]] = (sp, copy)
        raw = [l.rstrip('\r\n') for l in open(self.alignment)]   # keep cells byte-exact
        with open(out, 'w') as f:
            for (r, line), src in zip(rows, raw):
                cells = src.split(',')      # original text as-is ('' stays '')
                cells += ['.'] * (len(names) - len(cells))
                for k, key in d_newcol.items():
                    g = d_new[key].get(r)
                    if g is not None:
                        cells[k] = g
                print(','.join(cells), file=f)
        with open(prefix + '.rename.list', 'w') as f:
            for k, nm in enumerate(names, start=1):
                print('{}\t{}'.format(k, nm), file=f)
        with open(prefix + '.orthomap.tsv', 'w') as f:
            print('row\tref\tref_column\tcopy\tref_gene\tsample\tpicked\tweight'
                  '\tlost\tflag\tstatus\tkind', file=f)
            for t in log_rows:
                print('\t'.join(map(str, t)), file=f)
        logger.info('orthomap: {} cells filled -> {}\n  columns: {}\n  audit: {}'.format(
            n_filled, out, prefix + '.rename.list', prefix + '.orthomap.tsv'))
        logger.info('orthomap: next step: soi-wgdi genetrees {} <pep> <cds> '
                    'colnames={}.rename.list'.format(out, prefix))

    def compmap(self, cds, read1, read2=None, all_genes=False, min_frac=1.0, ref=None, prefix=None,
                title=None, ncpu=8, **kargs):
        '''Competitive mapping of reads to reference CDS baits.

        bait = all CDS of species ref (from the alignment csv), one sequence per
        gene: duplicated baits of identical sequence would compete with each
        other, which is not what the competitive mapping is meant to test.
        Reads are mapped with bwa mem and filtered to primary-only alignments
        (samtools view -G 12 -F 2304), so each read pair is assigned to at most
        one reference gene. Only the fully-retained baits are kept in the output
        bam (the all-bait bam is never written to disk) and depth is summarized
        per retained gene and copy.

        Bait ids are '{ref}-{colnum}_XG{row}', i.e. the '{taxon}-{gene}' layout
        HybPiper requires (gene id = the HybPiper gene directory, hence unique
        and '-' free), using the same XG numbering as genetrees. The bam is
        therefore ready for HybPiper reads_first.py --bwa --no-blast, which
        wants it named '{prefix}.bam' in the working directory, and the bwa
        index is dropped once the mapping is done.

        cds: all-species cds fasta (id = sp|geneid)
        read1/read2: fastq(.gz) reads
        ref: reference species name; column copies must end with _<copy>
        prefix: output prefix -> {prefix}.bait.fa {prefix}.bam {prefix}.depth.tsv
                {prefix}.target.cds'''
        from Bio import SeqIO
        import subprocess
        copy_sep = kargs.pop('copy_sep', '_')
        cov_cutoff = kargs.pop('cov_cutoff', None)
        idx_copy = []  # (col_index, copy)
        for i, cn in enumerate(self.colnames):
            if cn.startswith('{}{}'.format(ref, copy_sep)):
                idx_copy.append((i, cn[len(ref) + len(copy_sep):]))
        if not idx_copy:
            raise ValueError('No columns for ref {} in {}'.format(ref, self.colnames))
        # one cell per reference gene, preferring fully-retained rows so that a
        # gene keeps the same id as its target bait below
        d_cell = {}      # refgene -> (row, col_index), first occurrence in a retained row
        d_cell_all = {}  # refgene -> (row, col_index), first occurrence anywhere
        retained_rows = set()
        # min_frac=1.0（默认）＝原口径"全部拷贝非空"；0.8 表示 5 拷贝里至少 4 个非空即可
        import math
        keep_min = max(1, int(math.ceil(float(min_frac) * len(idx_copy))))
        for r, line in self.indexed():
            n_present = sum(1 for i, _ in idx_copy if line.genes[i] is not None)
            keep = n_present >= keep_min
            if keep:
                retained_rows.add(r)
            for i, _ in idx_copy:
                g = line.genes[i]
                if g is None:
                    continue
                if g not in d_cell_all:
                    d_cell_all[g] = (r, i)
                if keep and g not in d_cell:
                    d_cell[g] = (r, i)
        for g, c in d_cell_all.items():
            d_cell.setdefault(g, c)
        refs = set(d_cell_all)
        d_retain = {g: c for g, c in d_cell.items() if c[0] in retained_rows}
        logger.info('ref {} copies: {}; all ref genes: {}; genes with >= {}/{} copies: {}'.format(
            ref, [c for _, c in idx_copy], len(refs), keep_min, len(idx_copy), len(d_retain)))
        # all_genes=1：不做"完全保留"过滤 —— bam / 深度表 / target.cds 一致地用全部基因
        all_genes = bool(all_genes) and str(all_genes).lower() not in ('0', 'false', 'no', '')
        d_rows = d_retain if not all_genes else d_cell
        logger.info('all_genes={} min_frac={} -> {} genes used ({} with >= {}/{} copies)'.format(
            all_genes, min_frac, len(d_rows), len(d_retain), keep_min, len(idx_copy)))
        # ref itself may contain '-', so it is sanitized for the taxon slot; gene
        # ids never enter the id, so they may contain any character
        taxon = ref.replace('-', '_')
        def xid(cell):
            r, i = cell
            return '{}-{}_XG{}'.format(taxon, i + 1, r)
        # write bait fasta: all ref genes, one sequence per gene
        baitfile = '{}.bait.fa'.format(prefix)
        d_bait_gene = {}  # bait id (bam RNAME) -> refgene
        s_written = set()
        n = 0
        with open(baitfile, 'w') as f:
            for rc in SeqIO.parse(cds, 'fasta'):
                gene = rc.id
                if gene not in d_cell or gene in s_written:
                    continue
                bid = xid(d_cell[gene])
                rc.id = bid
                rc.description = bid
                SeqIO.write(rc, f, 'fasta')
                d_bait_gene[bid] = gene
                s_written.add(gene)
                n += 1
        logger.info('Written {} baits to {}'.format(n, baitfile))
        if n < len(refs):
            logger.warning('{} ref genes not found in {}'.format(len(refs) - n, cds))
        # bwa index + mem + primary-only + retained-only. The all-bait readings are
        # filtered on the fly, so the big all-bait bam is never written: only the
        # retained baits (the ones HybPiper assembles) reach the disk
        bamfile = '{}.bam'.format(prefix)
        idfile = '{}.kept.ids'.format(prefix)
        with open(idfile, 'w') as f:
            for g in d_rows:
                f.write('{}\n'.format(xid(d_rows[g])))
        # stale index of a previous run would not match the new bait ids
        run_cmd('rm -f {0}.amb {0}.ann {0}.bwt {0}.pac {0}.sa'.format(baitfile))
        cmds = ['bwa index {}'.format(baitfile)]
        reads = '{} {}'.format(read1, read2) if read2 else read1
        # keep bam unsorted (R1/R2 adjacent, required by HybPiper distribute); the sort
        # needed by samtools depth is piped, no sorted copy on disk
        # middle stage emits SAM text (no -b): the awk filter below reads text, a BAM
        # stream makes it emit garbage and the final samtools view -b - fails silently
        # compmap 的 bam 过滤：逐条判，判据是 RNAME + RNEXT（mate 的参考名），流式、常数内存
        #   自己 RNAME 不在保留集(m)          -> 丢
        #   RNEXT == '*'（mate 未比上）        -> 留   （单端测序就是这种：FLAG 无 0x1, RNEXT='*'）
        #   RNEXT == '=' 或 == RNAME（mate 同基因）-> 留
        #   RNEXT 是别的基因名                  -> 丢   （跨基因对；一对的两条会各自独立判成"丢"）
        # 注：SAM 允许在同一参考时把 RNEXT 写成 '=' 或参考名本身，故两种都判。
        cmds.append("bwa mem -t {} {} {} | samtools view -G 12 -F 2304 -h -S - | "
                    "awk 'NR==FNR{{m[$1]=1; next}} /^@/{{print; next}}"
                    " {{r=$3; if(!(r in m)) next; x=$7;"
                    "    if(x==\"*\" || x==\"=\" || x==r) print}}' {} - | "
                    "samtools view -b - > {}".format(ncpu, baitfile, reads, idfile, bamfile))
        for c in cmds:
            logger.info(c)
            run_cmd(c, logger=logger, fail_exit=True)
        # the bwa index stores the sequence names and is of no use downstream
        run_cmd('rm -f {0}.amb {0}.ann {0}.bwt {0}.pac {0}.sa'.format(baitfile))
        os.remove(idfile)
        # depth per gene: mean depth over gene length (retained baits only, hence
        # every row of the table is retained=1)
        depthfile = '{}.depth.tsv'.format(prefix)
        run_cmd("samtools sort -@ {} {} | samtools depth -a - | awk '{{s[$1]+=$3; n[$1]++}} END {{for (g in s) print g, s[g]/n[g]}}' > {}.gene".format(
            ncpu, bamfile, depthfile))
        # summarize per copy (bam RNAME = bait id -> refgene)
        d_depth = {}
        for line in open('{}.gene'.format(depthfile)):
            g, d = line.split()
            d_depth[d_bait_gene.get(g, g)] = float(d)
        with open(depthfile, 'w') as f:
            print('gene\tcopy\tretained\tdepth', file=f)
            for g, (r, i) in sorted(d_rows.items(), key=lambda x: (x[1][1], x[0])):
                print('{}\t{}\t{}\t{}'.format(
                    g, self.colnames[i][len(ref) + len(copy_sep):],
                    1 if g in d_retain else 0, d_depth.get(g, 0)), file=f)
        os.remove('{}.gene'.format(depthfile))
        # target baits for HybPiper: retained copies, ids identical to the RNAMEs
        bait_ret = '{}.target.cds'.format(prefix)
        with open(bait_ret, 'w') as f:
            for rc in SeqIO.parse(cds, 'fasta'):
                if rc.id not in d_rows:
                    continue
                bid = xid(d_rows[rc.id])
                rc.id = bid
                rc.description = bid
                SeqIO.write(rc, f, 'fasta')
        logger.info('Written {} (retained-copy baits)'.format(bait_ret))
        # summary: mean depth per copy (retained only)
        d_sum = {}
        for g, (r, i) in d_retain.items():
            d = d_depth.get(g, 0)
            d_sum.setdefault(self.colnames[i][len(ref) + len(copy_sep):], []).append(d)
        for c, ds in sorted(d_sum.items()):
            logger.info('copy {}: mean depth {:.2f} over {} genes'.format(
                c, sum(ds) / len(ds), len(ds)))
        # 每个亚基因组的深度分布：小提琴 + 中值（默认只用完全保留位点、除以总平均）
        # title 只认显式传入（不再从 prefix/sample 提取：换 prefix 会静默出错）
        plot_depth_violin(depthfile, outfigs='{}.depth.pdf'.format(prefix), ref=ref, title=title)

    def win_trees(self, pep, gff, win_size=50, win_step=10, min_ratio=0.7,
                  min_seqs=4, tmpdir='tmp', exclude_ref=False, root=None, **kargs):
        mkdirs(tmpdir)
        logger.info('vars: {}'.format(vars()))
        prefix = '{}/{}'.format(tmpdir, os.path.basename(self.alignment))
        # 物种名优先取 colnames（rename.list 的列名）；没给才回落到基因 id 的 '<sp>|' 前缀。
        #   原因：同一物种的多个拷贝列（如 Reevesia_pubescens_R / _H）基因 id 前缀相同，
        #   按前缀取会被去重成 _1/_2；de novo 样本的 id 又不带 '|'，会变成"每条基因一个物种"。
        species = self.colnames if self.colnames else self.species
        logger.info('species: {}'.format(species))

        logger.info('loading {}'.format(pep))
        d_seqs = {rc.id: rc for rc in SeqIO.parse(pep, 'fasta')}
        logger.info('loading {}'.format(gff))
        d_genes = Gff(gff).get_indexed_genes()
        logger.info('loading {}'.format(self.alignment))
        lines = []
        d_alnfiles = {}
        spmap = {}
        cmd_list = []
        nolost = 0
        nsp = len(species) - 1 if exclude_ref else len(species)
        for line in self:
            line.species = species
            valid = line.nonmissing
            if len(valid) == len(species):
                nolost += 1
            if exclude_ref:
                valid = valid[1:]
            if len(valid) < min_seqs or 1.0*len(valid)/nsp < min_ratio:
                continue
            id = line.id
            outSeq = '{}.{}'.format(prefix, id)
            f = open(outSeq, 'w')
            for gene, sp in valid:
                rc = d_seqs[gene]
                rc.id = sp
                SeqIO.write(rc, f, 'fasta')
            f.close()
            alnSeq = outSeq + '.aln'
            alnTrim = alnSeq + '.trimal'
            d_alnfiles[id] = alnTrim
            for sp in set(sp for _, sp in valid):
                spmap[sp] = sp   # catAln 用 idmap 认物种名（per-gene fasta 的 id 只有物种名，没有 "|"）
            cmds = []
            cmd = 'mafft --auto "{}" > "{}" 2> /dev/null'.format(
                outSeq, alnSeq)
            cmds += [cmd]
            cmd = 'trimal -automated1 -in "{}" -out "{}" &> /dev/null'.format(
                alnSeq, alnTrim)
            cmds += [cmd]
            cmds = ' && '.join(cmds)
            cmd_list += [cmds]
            lines += [line]
        logger.info('{} anchor genes'.format(len(d_alnfiles)))
        logger.info('{} non-lost genes'.format(nolost))
        if cmd_list:
            cmd_file = '{}.aln-cmds.list'.format(prefix)
            run_job(cmd_file, cmd_list=cmd_list, tc_tasks=100, by_bin=20)

        if root is None:
            root = species[1] if exclude_ref else species[0]
        logger.info('root: {}'.format(root))
        opts = '-o {}'.format(root)
        cmd_list = []
        d_treefiles = OrderedDict()
        for chrom, xlines in itertools.groupby(lines, lambda x: d_genes[x.id].chrom):
            xlines = list(xlines)
            ngenes = len(xlines)
            for i in range(0, ngenes, win_step):
                if ngenes - i < win_step:
                    continue
                id = '{}.{}'.format(chrom, i)
                lines = xlines[i:i+win_size]
                try:
                    start, end = xlines[i], xlines[i+win_step]
                except IndexError:
                    continue

                alnfiles = [d_alnfiles[line.id]
                            for line in lines if line.id in d_alnfiles]
                outALN = '{}.{}.aln'.format(prefix, id)
                with open(outALN, 'w') as f:
                    catAln(alnfiles, f, idmap=spmap)
                alnTrim = outALN + '.trimal'
                iqtreefile = alnTrim + '.treefile'
                treefile = alnTrim + '.tre'
                cmds = []
                cmd = 'trimal -automated1 -in "{}" -out "{}" &> /dev/null'.format(
                    outALN, alnTrim)
                cmds += [cmd]
                cmd = 'iqtree2 --redo -s "{}" -T 1 -B 1000 {} --mset JTT &> /dev/null'.format(
                    alnTrim, opts)
                cmds += [cmd]
                cmd = 'nw_reroot "{intre}" {root} | nw_prune - {root} '.format(
                    intre=iqtreefile, root=root,)
                cmd += ' | nw_topology -I - | nw_order - | nw_order - -c d | nw_order - > {}'.format(treefile)
                cmds += [cmd]
                cmds = ' && '.join(cmds)
                d_treefiles[(chrom, start, end)] = treefile
                cmd_list += [cmds]
        logger.info('{} windows'.format(len(d_treefiles)))
        cmd_file = '{}.concat-cmds.list'.format(prefix)
        run_job(cmd_file, cmd_list=cmd_list, tc_tasks=100, by_bin=1)

        outlist = '{}.wintrees'.format(self.alignment)
        outfig = outlist + '.pdf'
        try:
            from .topl_distribution import Block, plot_chrom      # 已移植进包（py3）
        except Exception as e:
            try:
                from topl_distribution import Block, plot_chrom    # 兼容旧的 PYTHONPATH 版
            except Exception as e2:
                logger.warning('topl_distribution 不可用（{} / {}）：只写 .wintrees 表、跳过 pdf'.format(e, e2))
                Block, plot_chrom = None, None
        d_blocks = OrderedDict()
        topos = []
        f = open(outlist, 'w')
        line = ['chrom', 'istart', 'iend', 'gstart', 'gend', 'topology']
        print('\t'.join(map(str, line)), file=f)
        for (chrom, start, end), treefile in list(d_treefiles.items()):
            sid, eid = start.id, end.id
            sg, eg = d_genes[sid], d_genes[eid]
            sidx, eidx = sg.index, eg.index
            topo = ColinearGroups().get_topology(treefile)
            line = [chrom, sidx, eidx, sid, eid, topo]
            print('\t'.join(map(str, line)), file=f)
            if Block is None:
                continue
            block = Block([d_genes[sid], d_genes[eid]])
            block.topl = topo
            try:
                d_blocks[chrom] += [block]
            except KeyError:
                d_blocks[chrom] = [block]
            topos += [topo]
        f.close()

        if plot_chrom is not None:
            plot_chrom(d_blocks, outfig, topos=topos)


class AlignmentLine:
    def __init__(self, line, indice=None):
        genes = []
        species = []
        for i, gene in enumerate(line.strip().split(',')):
            if i == 0:
                self.id = gene
            if indice and i not in set(indice):
                continue
            gene = None if gene == '.' or not gene else gene
            sp = None if gene is None else gene.split('|')[0]
            genes += [gene]
            species += [sp]
        self.genes = genes
        self.species = species

    def __iter__(self):
        return iter(self.genes)

    def __len__(self):
        return len(self.genes)

    def __hash__(self):
        return hash(self.id)

    @property
    def nonmissing(self):
        return [(g, sp) for g, sp in zip(self.genes, self.species) if g is not None]

    @property
    def missing_rate(self):
        return 1 - 1.0 * len(self.nonmissing) / len(self.genes)


def main():
    import sys
    subcmd = sys.argv[1]
    kargs = parse_kargs(sys.argv)
    alignment = sys.argv[2]
    if subcmd == 'wintrees':
        alignment, pep, gff = sys.argv[2:5]
        Alignment(alignment, **kargs).win_trees(pep, gff, **kargs)
    elif subcmd == 'sg_exp':
        alignment, tpmfile = sys.argv[2:4]
        Alignment(alignment, **kargs).sg_exp(tpmfile, **kargs)
    elif subcmd == 'sg_ks':
        alignment, ksfile, ref = sys.argv[2:5]
        reflines = Alignment(alignment, indice=ref)
        Alignment(alignment, **kargs).sg_ks(ksfile, reflines, **kargs)
    elif subcmd == 'sg_pair':
        alignment, idmap = sys.argv[2:4]
        Alignment(alignment, idmap=idmap, **kargs).sg_pair()
    elif subcmd == 'besthits':
        alignment, pol_indice, dip_indice, labels = sys.argv[2:6]
        blasts = sys.argv[6:]
        stats_besthits(alignment, pol_indice, dip_indice, labels,  blasts)
    elif subcmd == 'color_jcvi':
        alignment, bed,  gff = sys.argv[2:5]
        simples = sys.argv[5:]
        set_color_for_jcvi(alignment, bed,  gff, simples)
    elif subcmd == 'fillstat':
        alignment = sys.argv[2]
        Alignment(alignment, **kargs).fillstat(**kargs)
    elif subcmd == 'stat_sgs':
        alignment = sys.argv[2]
        Alignment(alignment, **kargs).stat_sgs()
    elif subcmd == 'to_bimat':  # binary matrix for iqtree
        alignment = sys.argv[2]
        Alignment(alignment, **kargs).to_bimat()
    elif subcmd == 'stat_sps':
        alignment = sys.argv[2]
        Alignment(alignment, **kargs).stat_sps()
    elif subcmd == 'high_retain':
        Alignment(alignment, **kargs).get_high_retain(**kargs)
    elif subcmd == 'high_loss':
        Alignment(alignment, **kargs).get_high_loss(**kargs)
    elif subcmd == 'genetrees':
        pep = sys.argv[3]
        # cds optional: pep-only trees (tree_from=pep) do not read it
        cds = sys.argv[4] if len(sys.argv) > 4 and '=' not in sys.argv[4] else None
        Alignment(alignment, **kargs).genetrees(pep, cds, **kargs)
    elif subcmd in ('baitmap', 'append_cols'):
        seqfile, sample = sys.argv[3:5]
        Alignment(alignment, **kargs).baitmap(seqfile, sample, **kargs)
    elif subcmd == 'compmap':
        cds, read1 = sys.argv[3:5]
        read2 = sys.argv[5] if len(sys.argv) > 5 and not sys.argv[5].count('=') else None
        Alignment(alignment, **kargs).compmap(cds, read1, read2, **kargs)
    elif subcmd == 'orthomap':
        orthologs = sys.argv[3]
        Alignment(alignment, **kargs).orthomap(orthologs, **kargs)
    elif subcmd == 'chrsplit':
        # chrsplit <aln> <gff> <refsp> [tmpdir=...]；老写法 chrsplit <aln> <tmpdir> <gff> <refsp> 仍接受
        if len(sys.argv) > 5 and '=' not in sys.argv[5]:
            tmpdir, gff, refsp = sys.argv[3:6]
            kargs['tmpdir'] = tmpdir
        else:
            gff, refsp = sys.argv[3:5]
        Alignment(alignment, **kargs).chrsplit(gff, refsp, **kargs)
    elif subcmd == 'swapcols':
        gff, chroms, col1, col2 = sys.argv[3:7]
        Alignment(alignment, **kargs).swapcols(gff, chroms, col1, col2, **kargs)
    elif subcmd == 'ks':
        # ks <alignment> <cds> <pep> colnames= col1= [col2=] [prefix=] [tmpdir=]
        #    [ncpu=1] [clean=1] [align_software=muscle]
        cds, pep = sys.argv[3:5]
        from .ks_align import run_ks
        run_ks(alignment, cds, pep, **kargs)
    elif subcmd == 'depthplot':
        # 只画图：soi-wgdi depthplot <深度表> <输出.pdf> [kargs]
        # 输出 pdf 必填 —— 缺了就直接报错，不许静默不出图
        if len(sys.argv) < 4 or sys.argv[3].count('='):
            raise SystemExit('ERROR: depthplot 需要输出路径：soi-wgdi depthplot <深度表> <输出.pdf> [kargs]')
        plot_depth_violin(alignment, outfigs=sys.argv[3], **kargs)
    elif subcmd == 'plot_ak':
        akfile = sys.argv[2]
        AK(akfile).plot(**kargs)
    elif subcmd == 'anc2jcvi':
        akfile = sys.argv[2]
        gff = sys.argv[3]
        AK(akfile).to_jcvi(gff=gff, **kargs)
    else:
        raise ValueError('Unknown sub command: {}'.format(subcmd))


if __name__ == '__main__':
    main()
