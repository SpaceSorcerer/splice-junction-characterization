#!/usr/bin/env python3
"""
Pre-indexed NCLS + dict + np.searchsorted acceleration for splicejunxchx.
Produces mathematically identical output to func_file.extract_spljnc and
func_file.closest_splice_sites while avoiding O(N_gtf) pandas scans per junction.
"""
from collections import Counter
import numpy as np
import pandas as pd
from ncls import NCLS

POSSIBLE_ELEMENTS = (
    'gene', 'transcript', 'exon', 'CDS',
    'start_codon', 'stop_codon', 'five_prime_utr', 'three_prime_utr',
)
POSSIBLE_ELEMENTS_CLEAN = {k: k.replace('_', '') for k in POSSIBLE_ELEMENTS}


class StrandChromIndex:
    """Per-(chromosome, strand) pre-indexed structure for O(log N) junction annotation."""

    def __init__(self, gtf_chr_df, spl_junc_df, cons_map):
        self.cons_map = cons_map
        # Store compact numpy arrays for gtf_chr rows
        n = len(gtf_chr_df)
        self.n = n
        if n > 0:
            starts = gtf_chr_df['start'].to_numpy(dtype=np.int64)
            ends = gtf_chr_df['end'].to_numpy(dtype=np.int64)
            ids = np.arange(n, dtype=np.int64)
            self.starts = starts
            self.ends = ends
            self.features = gtf_chr_df['feature'].to_numpy()
            self.gene_ids = gtf_chr_df['gene_id'].to_numpy()
            self.tx_ids = gtf_chr_df['transcript_id'].to_numpy()
            self.exon_ids = gtf_chr_df['exon_id'].to_numpy()
            self.seqnames = gtf_chr_df['seqname'].astype(str).to_numpy()
            # NCLS uses half-open [start, end) -> pass ends + 1 for 1-based closed [start, end]
            self.ncls = NCLS(starts, ends + 1, ids)

            # Pre-group exons by transcript_id and gene_id
            ex_mask = self.features == 'exon'
            ex_starts = starts[ex_mask]
            ex_ends = ends[ex_mask]
            ex_tids = self.tx_ids[ex_mask]
            ex_gids = self.gene_ids[ex_mask]
            ex_eids = self.exon_ids[ex_mask]

            tx_tmp = {}
            gene_tmp = {}
            for s, e, tid, gid, eid in zip(ex_starts, ex_ends, ex_tids, ex_gids, ex_eids):
                if isinstance(tid, str):
                    lst = tx_tmp.get(tid)
                    if lst is None:
                        tx_tmp[tid] = ([s], [e])
                    else:
                        lst[0].append(s)
                        lst[1].append(e)
                if isinstance(gid, str):
                    gl = gene_tmp.get(gid)
                    if gl is None:
                        gene_tmp[gid] = ([s], [e], [eid])
                    else:
                        gl[0].append(s)
                        gl[1].append(e)
                        gl[2].append(eid)

            self.tx_exons = {
                tid: (np.array(v[0], dtype=np.int64), np.array(v[1], dtype=np.int64))
                for tid, v in tx_tmp.items()
            }
            self.gene_exons = {
                gid: (np.array(v[0], dtype=np.int64), np.array(v[1], dtype=np.int64), v[2])
                for gid, v in gene_tmp.items()
            }
        else:
            self.ncls = None
            self.tx_exons = {}
            self.gene_exons = {}

        # Pre-sort unique annotated junction starts & ends for closest_splice_sites
        if spl_junc_df is not None and len(spl_junc_df) > 0:
            self.sj_starts = np.sort(spl_junc_df['start'].to_numpy(dtype=np.int64))
            self.sj_ends = np.sort(spl_junc_df['end'].to_numpy(dtype=np.int64))
            self.sj_starts_set = set(self.sj_starts.tolist())
            self.sj_ends_set = set(self.sj_ends.tolist())
        else:
            self.sj_starts = np.array([], dtype=np.int64)
            self.sj_ends = np.array([], dtype=np.int64)
            self.sj_starts_set = set()
            self.sj_ends_set = set()

    def _query_point(self, pos):
        if self.ncls is None:
            return []
        return [idx for _, _, idx in self.ncls.find_overlap(int(pos), int(pos) + 1)]

    def _annotate_site(self, pos, chrom_label):
        idxs = self._query_point(pos)
        feats_list = [self.features[i] for i in idxs]
        feats_set = set(feats_list)
        out = {
            POSSIBLE_ELEMENTS_CLEAN[k]: (1 if k in feats_set else 0)
            for k in POSSIBLE_ELEMENTS
        }
        n_tx_all = feats_list.count('transcript')
        if n_tx_all != 0:
            n_ex_all = feats_list.count('exon')
            in_intron = 0 if n_tx_all == n_ex_all else 1
        else:
            in_intron = np.nan

        # Group overlapping row indices by gene_id preserving first-seen order
        by_gene = {}
        for i in idxs:
            g = self.gene_ids[i]
            if isinstance(g, str):
                lst = by_gene.get(g)
                if lst is None:
                    by_gene[g] = [i]
                else:
                    lst.append(i)

        con_intron = []
        con_exon = []
        junctions = []

        for geneid, g_idxs in by_gene.items():
            g_feats = [self.features[i] for i in g_idxs]
            n_tx = g_feats.count('transcript')
            if n_tx == 0:
                con_intron.append(np.nan)
                con_exon.append(np.nan)
                continue

            n_ex = g_feats.count('exon')
            if n_tx == n_ex:
                # Check if any overlapping exon_id is in cons_exons for this gene
                found_ce = None
                for i in g_idxs:
                    if self.features[i] == 'exon':
                        eid = self.exon_ids[i]
                        ce = self.cons_map.get((geneid, eid))
                        if ce is not None:
                            found_ce = ce
                            break
                if found_ce is not None:
                    con_exon.append(f"{geneid}:exon:{found_ce[0]}-{found_ce[1]}")
                else:
                    con_exon.append(0)
                con_intron.append(np.nan)
                for i in g_idxs:
                    if self.features[i] == 'exon':
                        c = self.seqnames[i]
                        c = c if c.startswith('chr') else 'chr' + c
                        junctions.append(f"{geneid}:{c}:exon:{self.starts[i]}-{self.ends[i]}")
            elif n_ex > 0:
                con_exon.append(0)
                con_intron.append(0)
                for i in g_idxs:
                    if self.features[i] == 'exon':
                        c = self.seqnames[i]
                        c = c if c.startswith('chr') else 'chr' + c
                        junctions.append(f"{geneid}:{c}:exon:{self.starts[i]}-{self.ends[i]}")
                tx_cnt = Counter(self.tx_ids[i] for i in g_idxs if isinstance(self.tx_ids[i], str))
                for tran, cnt in tx_cnt.items():
                    if cnt == 1:
                        tx_e = self.tx_exons.get(tran)
                        if tx_e is not None:
                            st_a, en_a = tx_e
                            lt = en_a[en_a < pos]
                            gt = st_a[st_a > pos]
                            near_end = int(lt.max()) if len(lt) > 0 else np.nan
                            near_start = int(gt.min()) if len(gt) > 0 else np.nan
                        else:
                            near_end = np.nan
                            near_start = np.nan
                        junctions.append(f"{geneid}:{chrom_label}:intron:{near_end + 1}-{near_start - 1}")
            else:
                # Only transcripts, no overlapping exons -> intronic
                ge = self.gene_exons.get(geneid)
                if ge is not None:
                    st_a, en_a, eid_l = ge
                    lt_mask = en_a < pos
                    gt_mask = st_a > pos
                    max_end = int(en_a[lt_mask].max()) if lt_mask.any() else None
                    min_start = int(st_a[gt_mask].min()) if gt_mask.any() else None
                    end_ce = None
                    if max_end is not None:
                        for idx_e in np.where(en_a == max_end)[0]:
                            ce = self.cons_map.get((geneid, eid_l[idx_e]))
                            if ce is not None:
                                end_ce = ce
                                break
                    start_ce = None
                    if min_start is not None:
                        for idx_s in np.where(st_a == min_start)[0]:
                            ce = self.cons_map.get((geneid, eid_l[idx_s]))
                            if ce is not None:
                                start_ce = ce
                                break
                    if end_ce is None or start_ce is None:
                        con_intron.append(0)
                    else:
                        con_intron.append(f"{geneid}:intron:{end_ce[1] + 1}-{start_ce[0] - 1}")
                else:
                    con_intron.append(0)
                con_exon.append(np.nan)
                tx_cnt = Counter(self.tx_ids[i] for i in g_idxs if isinstance(self.tx_ids[i], str))
                for tran, cnt in tx_cnt.items():
                    if cnt == 1:
                        tx_e = self.tx_exons.get(tran)
                        if tx_e is not None:
                            st_a, en_a = tx_e
                            lt = en_a[en_a < pos]
                            gt = st_a[st_a > pos]
                            near_end = int(lt.max()) if len(lt) > 0 else np.nan
                            near_start = int(gt.min()) if len(gt) > 0 else np.nan
                        else:
                            near_end = np.nan
                            near_start = np.nan
                        junctions.append(f"{geneid}:{chrom_label}:intron:{near_end + 1}-{near_start - 1}")

        ce_vals = [x for x in con_exon if x not in (0, np.nan) and not (isinstance(x, float) and np.isnan(x))]
        ci_vals = [x for x in con_intron if x not in (0, np.nan) and not (isinstance(x, float) and np.isnan(x))]
        if ce_vals:
            out['constitutiveexon'] = ';'.join(ce_vals)
        elif 0 in con_exon:
            out['constitutiveexon'] = 0
        else:
            out['constitutiveexon'] = 'NA'

        if ci_vals:
            out['constitutiveintron'] = ';'.join(ci_vals)
        elif 0 in con_intron:
            out['constitutiveintron'] = 0
        else:
            out['constitutiveintron'] = 'NA'

        junctions = list(set(junctions))
        out['intron'] = in_intron
        if out['gene'] == 1:
            out['gene'] = ';'.join(list(set(itm.split(':', 1)[0] for itm in junctions)))
        if out['exon'] == 1:
            out['exon'] = ';'.join(s.split(':')[0] + ':' + s.split(':')[-1] for s in junctions if ':exon:' in s)
        if out['intron'] == 1:
            out['intron'] = ';'.join(s.split(':')[0] + ':' + s.split(':')[-1] for s in junctions if ':intron:' in s)
        return out

    def extract_spljnc(self, splice_jnc, strand):
        if strand == '+':
            five_ss = int(splice_jnc.first_base)
            three_ss = int(splice_jnc.last_base)
        else:
            five_ss = int(splice_jnc.last_base)
            three_ss = int(splice_jnc.first_base)
        c = str(splice_jnc.chr)
        chrom_label = c if c.startswith('chr') else 'chr' + c
        dict_five = self._annotate_site(five_ss, chrom_label)
        dict_three = self._annotate_site(three_ss, chrom_label)
        dict_five['strandofgene'] = strand
        dict_three['strandofgene'] = strand
        return dict_five, dict_three

    @staticmethod
    def _nearest_diffs(arr, pos):
        if len(arr) == 0:
            return np.nan, np.nan
        # left: max(arr[arr <= pos] - pos) -> arr[idx_r - 1] - pos where idx_r = searchsorted(arr, pos, 'right')
        idx_r = np.searchsorted(arr, pos, side='right')
        left = int(arr[idx_r - 1] - pos) if idx_r > 0 else np.nan
        # right: min(arr[arr >= pos] - pos) -> arr[idx_l] - pos where idx_l = searchsorted(arr, pos, 'left')
        idx_l = np.searchsorted(arr, pos, side='left')
        right = int(arr[idx_l] - pos) if idx_l < len(arr) else np.nan
        return left, right

    def closest_splice_sites(self, jnc):
        fb = int(jnc.first_base)
        lb = int(jnc.last_base)
        fb_annotation = 1 if fb in self.sj_starts_set else 0
        lb_annotation = 1 if lb in self.sj_ends_set else 0
        fb_left_start, fb_right_start = self._nearest_diffs(self.sj_starts, fb)
        fb_left_end, fb_right_end = self._nearest_diffs(self.sj_ends, fb)
        lb_left_start, lb_right_start = self._nearest_diffs(self.sj_starts, lb)
        lb_left_end, lb_right_end = self._nearest_diffs(self.sj_ends, lb)
        if jnc.strand == 1:
            return {
                "5ss_to_upstream5ss": fb_left_start, "5ss_to_upstream3ss": fb_left_end,
                "5ss_to_downstream5ss": fb_right_start, "5ss_to_downstream3ss": fb_right_end,
                "3ss_to_upstream5ss": lb_left_start, "3ss_to_upstream3ss": lb_left_end,
                "3ss_to_downstream5ss": lb_right_start, "3ss_to_downstream3ss": lb_right_end,
                "5annotated": fb_annotation, "3annotated": lb_annotation,
            }
        else:
            return {
                "3ss_to_upstream5ss": fb_right_end, "3ss_to_upstream3ss": fb_right_start,
                "3ss_to_downstream5ss": fb_left_end, "3ss_to_downstream3ss": fb_left_start,
                "5ss_to_upstream5ss": lb_right_end, "5ss_to_upstream3ss": lb_right_start,
                "5ss_to_downstream5ss": lb_left_end, "5ss_to_downstream3ss": lb_left_start,
                "5annotated": lb_annotation, "3annotated": fb_annotation,
            }


def build_cons_map(cons_exons_df):
    cons_map = {}
    for row in cons_exons_df.itertuples(index=False):
        key = (row.gene_id, row.exon_id)
        if key not in cons_map:
            cons_map[key] = (int(row.start), int(row.end))
    return cons_map
