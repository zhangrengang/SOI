# coding: utf-8
import sys
from collections import OrderedDict, Counter
from Bio import SeqIO, Phylo
from .small_tools import mkdirs, flatten, test_s, test_f
from .RunCmdsMP import run_cmd, run_job, logger

from .mcscan import Gff, gene2species, GenetreesTitle, KaKsParser, seq2dict
from .OrthoFinder import catAln, format_id_for_iqtree
from .creat_ctl import sort_version

colors_lst = ['#980000','#00ffff','#0000ff','#4a86e8','#ff9900','#ffff00',
    '#9900ff','#ff00ff','#274e13','#000000','#7f6000',
    '#a64d79','#6aa84f','#fff2cc','#47a952','#3ea6b6','#a5b805','#8f9276','#ca8d7c',
    '#ff0000', '#00ff00','#20124d',]

d_TOP = {'(((Eriobotrya_japonica_A,Malus_x_domestica_A),(Eriobotrya_japonica_B,Malus_x_domestica_B)),Gillenia_trifoliata);': 'topl1',
		 '((Eriobotrya_japonica_A,Malus_x_domestica_A),((Eriobotrya_japonica_B,Malus_x_domestica_B),Gillenia_trifoliata));': 'topl2',
		 '(((Eriobotrya_japonica_A,Malus_x_domestica_A),Gillenia_trifoliata),(Eriobotrya_japonica_B,Malus_x_domestica_B));': 'topl3',
		}
tmpdir = 'tmp/'
d_TOP = OrderedDict([
	('((((Crataegus_pinnatifida_A,Malus_x_domestica_A),(Crataegus_pinnatifida_B,Malus_x_domestica_B)),Gillenia_trifoliata));', 'topoI'),
	('(((Crataegus_pinnatifida_A,Malus_x_domestica_A),((Crataegus_pinnatifida_B,Malus_x_domestica_B),Gillenia_trifoliata)));', 'topoII'),
	('((((Crataegus_pinnatifida_A,Malus_x_domestica_A),Gillenia_trifoliata),(Crataegus_pinnatifida_B,Malus_x_domestica_B)));', 'topoIII'),
])
SP_Pairs = [('Crataegus_pinnatifida_A', 'Malus_x_domestica_B'),
			('Gillenia_trifoliata', 'Crataegus_pinnatifida_A'),
			('Gillenia_trifoliata', 'Malus_x_domestica_B'),]
BS= [(0,50,80), ('All(BS>10)', 'BS>50', 'BS>80')]
ROOT = 'Prunus_persica'
global d_COLOR #= dict(zip(['topoI', 'topoII', 'topoIII'], ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']))


def concat_alignments(datafile, outALN=sys.stdout):
	inALNs = []
	idmap = {}
	for line in Genetrees(datafile):
		og = line.OG
		seqfile = '{}/{}.fa.aln.trimal'.format(tmpdir, og)
		genes = line.genes
		sps = line.species
		inALNs += [seqfile]
		for sp, gene in zip(sps, genes):
			gene = format_id_for_iqtree(gene)
			idmap[gene] = sp
	catAln(inALNs, outALN, idmap=idmap)
def concat_cdsalignments(datafile, cdsfile, pepfile, tmpdir='tmp-alns'):
	mkdirs(tmpdir)
	d_cds = seq2dict(cdsfile)
	d_pep = seq2dict(pepfile)
	cmd_list = []
	cdsfiles, pepfiles = [], []
	cdsALN = datafile + '.cds.aln' 
	pepALN = datafile + '.pep.aln'
	for line in Genetrees(datafile):
		og = line.OG
		genes = line.genes
		sps = line.species
		out_cds = '{}/{}.cds'.format(tmpdir, og)
		out_pep = '{}/{}.pep'.format(tmpdir, og)
		fcds = open(out_cds, 'w')
		fpep = open(out_pep, 'w')
		for sp, gene in zip(sps, genes):
			rc = d_cds[gene]
			rc.id = sp
			SeqIO.write(rc, fcds, 'fasta')
			rc = d_pep[gene]
			rc.id = sp
			SeqIO.write(rc, fpep, 'fasta')
		fcds.close()
		fpep.close()
		cdsAln = out_cds + '.aln'
		pepAln = out_pep + '.aln'
		cdsTrim = cdsAln + '.trimal'
		pepTrim = pepAln + '.trimal'
		cmds = []
		cmd = 'mafft --auto {} > {} '.format(out_pep, pepAln)
#		cmds += [cmd]
		cmd = 'trimal -automated1 -in {} -out {} &> /dev/null'.format(pepAln, pepTrim)
#		cmds += [cmd]
		cmd = 'pal2nal.pl {} {} -output fasta > {}'.format(pepAln, out_cds, cdsAln)
#		cmds += [cmd]
		cmd = 'trimal -automated1 -in {} -out {} &> /dev/null'.format(cdsAln, cdsTrim)
#		cmds += [cmd]
		opts = '-o {}'.format(ROOT)
		for alnfile in [pepTrim, ]: # [pepTrim, cdsTrim]
			cmd = 'iqtree -redo -s {} -nt AUTO -bb 1000 {} -bnni &> /dev/null'.format(alnfile, opts)
			cmds += [cmd]
			iqtreefile = alnfile + '.treefile'
			rooted_treefile = alnfile + '.tre'
			cmd = 'nw_reroot {intre} {root} | nw_prune - {root} '.format(intre=iqtreefile, root=ROOT)
			cmd += ' | nw_topology -I - | nw_order - | nw_order - -c d | nw_order - > {}'.format(rooted_treefile)
			cmds += [cmd]
		cmds = ' && '.join(cmds)
		cmd_list += [cmds]
		cdsfiles += [cdsTrim]
		pepfiles += [pepTrim]
	run_job(cmd_list=cmd_list, tc_tasks=100)
#	with open(cdsALN, 'w') as fout:
#		catAln(cdsfiles, fout)
#	with open(pepALN, 'w') as fout:
#		catAln(pepfiles, fout)
		
def topo_length(datafile, fout=sys.stdout):
	from Bio import SeqIO
	out_len = '{}.topo_len'.format(datafile)
	out_bs = '{}.topo_bs'.format(datafile)
	fout = open(out_len, 'w')
	fout2 = open(out_bs, 'w')
	line = ['topo', 'length', 'BS']
	print('\t'.join(line), file=fout)
	line = ['topo', 'length', 'BS']
	print('\t'.join(line), file=fout2)
	for line in Genetrees(datafile):
		og = line.OG
		bs = line.min_bootstrap
		topl = line.topology_species
		topltype = d_TOP.get(topl, 'others')
		seqfile = '{}/{}.fa.aln.trimal'.format(tmpdir, og)
		for rc in SeqIO.parse(seqfile, 'fasta'):
			leng = len(rc.seq)
			break
		for cutoff, mark in zip(*BS):
			if bs > cutoff:
				line = [topltype, leng, mark]
				line = list(map(str, line))
				print('\t'.join(line), file=fout)
		line = [topltype, leng, bs]
		line = list(map(str, line))
		print('\t'.join(line), file=fout2)
	fout.close()
	fout2.close()
def topo_count(datafile, fout=sys.stdout):
	d_topo = {}
	for line in Genetrees(datafile):
		bs = line.min_bootstrap
		topl = line.topology_species
		#line.topltype = d_TOP.get(topl, 'others')
		for cutoff, mark in zip(*BS):
			if bs > cutoff:
				try: d_topo[mark] += [topl]
				except KeyError: d_topo[mark] = [topl]
	out_count = '{}.topo_count'.format(datafile)
	out_freq = '{}.topo_freq'.format(datafile)
	fout = open(out_count, 'w')
	fout2 = open(out_freq, 'w')
	line = ['x', 'topo', 'BS', 'count', 'freq', 'topology']
	print('\t'.join(line), file=fout)
	line = [ 'BS', 'topo', 'count', 'freq']
	print('\t'.join(line), file=fout2)
	for mark, lines in list(d_topo.items()):
		total = len(lines)
		d_count = Counter(lines)
		i = 0
		d_xcount = {}
		for topl, count in sorted(list(d_count.items()), key=lambda x:-x[1]):
			i += 1
			topltype = d_TOP.get(topl, 'others')
			freq = 1.0*count/total
			line = [i, topltype, mark, count, freq, topl]
			line = list(map(str, line))
			print('\t'.join(line), file=fout)
			if topl in d_TOP:
				d_xcount[topltype] = count
		tot = sum(d_xcount.values())
		for topltype, count in list(d_xcount.items()):
			freq = 1.0*count/tot
			line = [mark, topltype, count, freq]
			line = list(map(str, line))
			print('\t'.join(line), file=fout2)
	fout.close()

	fout2.close()

def bin_ks(datafile, kaks, ):
	d_ks = KaKsParser(kaks).to_dict()
	outfile = datafile + '.ks.data'
	fout = open(outfile, 'w')
	line = ['pair', 'value', 'topo', 'gene1', 'gene2']
	print('\t'.join(line), file=fout)
	for line in Genetrees(datafile):
		genes = line.genes
		sps = line.species
		topl = line.topology_species
		cmd = 'echo "{}" | '
		try: topltype = d_TOP[topl]
		except KeyError: continue
		d_sps = dict(list(zip(sps, genes)))
		for sp1, sp2 in SP_Pairs:
			g1, g2 = d_sps[sp1], d_sps[sp2]
			try: ks = d_ks[(g1, g2)]
			except KeyError:
				print((g1, g2), 'no Ks got', file=sys.stderr)
				continue
			line = [sp1+'-'+sp2, ks, topltype, g1, g2]
			line = list(map(str, line))
			print('\t'.join(line), file=fout)
	fout.close()

def map_to_chroms(datafile, gff, taxon, fout=sys.stdout, min_genes=0.02, min_bs=0, win_size=50, subsps=None):
	prefix = datafile if subsps is None else subsps
	gff = Gff(gff)
	d_tops = {}
	# parse genetrees
	for line in Genetrees(datafile):
		bs = line.min_bootstrap
		if bs < min_bs:
			continue
		genes = line.genes
		sps = list(map(gene2species, genes))
		topl = line.topology_species
		if subsps is not None:
			cmd = 'echo "{}" |nw_prune - `cat {}` -v | nw_order - | nw_order - -c d | nw_order -'.format(topl, subsps)
			topl, _, _ = run_cmd(cmd)
			topl = topl.strip()
#		if topl not in d_TOP:
#			continue
		topltype = topl #d_TOP[topl] if topl in d_TOP else 'others'
		# print(sps, genes, file=sys.stderr)
		for sp, gene in zip(sps, genes):
			if sp == taxon:
				d_tops[gene] = topltype
	d_count = Counter(list(d_tops.values()))
	global d_COLOR
	d_COLOR = dict(list(zip(d_count, colors_lst)))

	for i, (topo, count) in enumerate(d_count.items()):
		color = d_COLOR[topo]
		cmd = 'echo "{topo}" | nw_display -d "stroke:{color}" -s - > {prefix}_topo_{i}_{count}.svg && \
svg2pdf {prefix}_topo_{i}_{count}.svg && rm {prefix}_topo_{i}_{count}.svg '.format(
			topo=topo, color=color, i=i, count=count, prefix=prefix)
		run_cmd(cmd)
	print(len(d_tops), d_count, file=sys.stderr)
	print(d_COLOR, file=sys.stderr)

	d_gff = gff.get_indexed_genes()
	chroms = set([])
	lines = []
	i = 0
	# get gene info
	for gene, line in list(d_gff.items()):
		if not line.species == taxon:
			continue
		if not gene in d_tops:
			i += 1
			#if i <20:
			# print(gene, file=sys.stderr)
			continue
		chroms.add(line.chrom)
		line.topl = d_tops[gene]
		lines += [line]
	ngenes = len(lines)
	chroms = sort_version(chroms)
	d_chroms = OrderedDict()
	# sort, by gene
	for line in sorted(lines, key=lambda x: (chroms.index(x.chrom), x.index)):
		chrom = line.chrom
		try: d_chroms[chrom] += [line]
		except: d_chroms[chrom] = [line]

		line = [line.chrom, line.index, line.topl, line.gene, line.start, line.end]
		line = list(map(str, line))
		print('\t'.join(line), file=fout)
	i = 0
	# get blocks
	out_blk = '{}.topo_blocks'.format(prefix)		# stat by block
	out_win = '{}.topo_windows'.format(prefix)	# stat by windows
	out_chr = '{}.topo_chrcount'.format(prefix)	# stat by chr
	f_blk = open(out_blk, 'w')
	line = ['ichr', 'chr', 'topo', 'gstr', 'glen', 'blen']
	print('\t'.join(line), file=f_blk)
	f_win = open(out_win, 'w')
	line = ['ichr', 'chr', 'widx', 'wstr', 'topo', 'count', 'freq', ]
	print('\t'.join(line), file=f_win)
	f_chr = open(out_chr, 'w')
	line = ['ichr', 'chr', 'topo', 'count', 'freq', ]
	print('\t'.join(line), file=f_chr)
	d_blocks = OrderedDict()
	for chrom, genes in list(d_chroms.items()):
		ncgenes = len(genes)
		if ncgenes < min_genes*ngenes:
			continue
		i += 1
		# by chr
		d_count = Counter([gene.topl for gene in genes])
		for topo, count in sorted(d_count.items()):
			line = [i, chrom, topo, count, 1.0*count/ncgenes]
			line = list(map(str, line))
			print('\t'.join(line), file=f_chr)
		# by blocks
		blocks = list(genes2blocks(genes))
		d_blocks[chrom] = blocks
		for block in blocks:
			topo = block[0].topl
			line = [i, chrom, topo, block.start, block.glen, block.blen]
			line = list(map(str, line))
			print('\t'.join(line), file=f_blk)
		# by windows
		windows = list(genes2windows(genes, win_size, win_size/2))
		j = 0
		for window in windows:
			j += 1
			d_count = Counter([gene.topl for gene in window])
			for topo, count in sorted(d_count.items()):
				line = [i, chrom, j, window.start, topo, count, 1.0*count/window.size]
				line = list(map(str, line))
				print('\t'.join(line), file=f_win)

	f_blk.close()
	f_win.close()
	f_chr.close()
	
	# random sample
	out_rnd = '{}.topo_random'.format(prefix)
	f_rnd = open(out_rnd, 'w')
	line = ['ichr', 'topo', 'count', 'freq', ]
	print('\t'.join(line), file=f_rnd)
	import random
	rep = len(lines)/win_size*2+1
	print(rep)
	for i in range(rep):
		genes = random.sample(lines, win_size)
		d_count = Counter([gene.topl for gene in genes])
		for topo, count in sorted(d_count.items()):
			line = [i, topo, count, 1.0*count/win_size]
			line = list(map(str, line))
			print('\t'.join(line), file=f_rnd)
	f_rnd.close()

	# bar
	outfig = prefix + '_chrbar.pdf'
	plot_chrom(d_blocks, outfig)
def _create_colors(n):
	"""调色板（原来从 ~/src/Stairway_plot.py 取，那份是 py2，这里就地实现）"""
	import numpy as np
	from matplotlib import cm
	if n <= 10:
		cmap = cm.get_cmap('tab10')
	elif n <= 20:
		cmap = cm.get_cmap('tab20')
	else:
		cmap = cm.get_cmap('viridis', n)
	return cmap(np.linspace(0, 1, n))


def create_colors_from_topos(topos, min_ratio=0.005):
	n = len(topos)
	d_count = Counter(topos)
	top = [k for k, c in list(d_count.items()) if 1.0*c/n > min_ratio]
	colors = _create_colors(len(top)+1)
	d_colors = {}
	for i, (topo, c) in enumerate(d_count.items()):
		try: color = colors[i]
		except IndexError: color = colors[-1]
		d_colors[topo] = color
	return d_colors
def plot_chrom(d_chroms, outfig, topos=None):	# sorted
	import matplotlib.pyplot as plt
	if topos is not None:
		d_COLOR = create_colors_from_topos(topos)
	width, height = 10, 6
	bar_width = 0.6
	plt.figure(figsize=(width, height))
	labels = list(d_chroms.keys())
	ax = plt.subplot(111)
	for i, (chrom, blocks) in enumerate(d_chroms.items()):
		i = i+1
		yoffset = 0
		last_end = 0
		for block in blocks:
			start, end = block.start, block.end
			blank = start - last_end - 1
			if blank:
				plt.bar(i, blank, width=bar_width, color='white', bottom=yoffset, align='center')
				yoffset += blank
			last_end = end
			length = block.glen
			try: topo = block[0].topl
			except: topo = block.topl
			color = d_COLOR[topo]
			plt.bar(i, length, width=bar_width, color=color, bottom=yoffset, align='center')
			yoffset += length
#	plt.xticks(range(i+1), labels, fontsize='xx-large')
	ax.xaxis.set_tick_params(length=0)
	ax.spines['right'].set_color('none')
	ax.spines['top'].set_color('none')
#	ax.spines['left'].set_color('none')
	ax.spines['bottom'].set_color('none')
#	ax.yaxis.set_ticks([])
	plt.savefig(outfig, bbox_inches='tight', transparent=True)

def genes2windows(genes, win_size, win_step):
	for i in range(0, len(genes), win_step):
		yield Block(genes[i:i+win_size])
def genes2blocks(genes, min_n=3):
	block = []
	last_topl = ''
	for gene in genes:
		topl = gene.topl
		if block and topl != last_topl:
			if len(block) >= min_n:
				yield Block(block)
			block = []
		block += [gene]
		last_topl = topl
	if len(block) >= min_n:
		yield Block(block)
class Block:
	def __init__(self, genes):
		self.genes = genes	# sorted
	def __iter__(self):
		return iter(self.genes)
	def __getitem__(self, index):
		if isinstance(index, int):
			return self.genes[index]
		else:
			return self.__class__(self.genes[index])
	def __len__(self):
		return self.end - self.start + 1
	@property
	def size(self):
		return len(self.genes)
	@property
	def start(self):
		return self.genes[0].index
	@property
	def end(self):
		return self.genes[-1].index
	@property
	def blen(self): # length in base pair
		sgene = self.genes[0]
		start = min(sgene.start, sgene.end)
		egene = self.genes[-1]
		end = max(egene.start, egene.end)
		return end - start + 1
	@property
	def glen(self):	# length in gene
		return len(self)
		#return self.size

class Genetrees:
	def __init__(self, datafile):
		self.datafile = datafile
	def __iter__(self):
		return self._parse()
	def _parse(self):
		i = 0
		for line in open(self.datafile):
			line = line.strip().split()
			i += 1
			if i == 1:
				title = line
				continue
			yield GenetreesLine(line, title)

class GenetreesLine:
	ctypes = [str, str, str, int, str, str, str]
	def __init__(self, line, title=None):
		for k, v, t in zip(title, line, self.ctypes):
			setattr(self, k, t(v))
		self.genes = self._parse_value(self.genes)
	def _parse_value(self, value, sep=','):
		if sep in set(str(value)):
			return value.split(sep)
		return value
	@property
	def species(self):
		return list(map(gene2species, self.genes))	
def main():
	subcmd = sys.argv[1]
	sys.argv.pop(1)
	if subcmd == 'map_to_chroms':
		datafile, gff, taxon = sys.argv[1:4]
		try: subsps= sys.argv[4]
		except IndexError: subsps = None
		map_to_chroms(datafile, gff, taxon, subsps=subsps)	
	elif subcmd == 'bin_ks':
		datafile, kaks = sys.argv[1:3]
		bin_ks(datafile, kaks)
	elif subcmd == 'topo_len':
		datafile = sys.argv[1]
		topo_length(datafile)
	elif subcmd == 'topo_count':
		datafile = sys.argv[1]
		topo_count(datafile)
	elif subcmd == 'concat_aln':
		datafile = sys.argv[1]
		concat_alignments(datafile, outALN=sys.stdout)
	elif subcmd == 'concat_cds':
		datafile, cdsfile, pepfile = sys.argv[1:4]
		concat_cdsalignments(datafile, cdsfile, pepfile)
	else:
		raise ValueError('unknown subcmd: {}'.format(subcmd))
if __name__ == '__main__':
	main()
