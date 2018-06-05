# [mem_sort_dedup_patch](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwamem.c#L437)
```c
int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a)
```

### called by
-    mem_align1_core
-    mem_matesw

### ks_introsort
sort by the END position!

### compare algreg_t one by one 
-    calulate overlap length on the reference
-    calulate overlap length on the query
-    calulate min ref len in alignment
-    calulate min qry len in alignment
### delete the hit if overlap length> mask_level_redun

### if ( score > 0 && q->rb < p->rb ) then merge two hits 以下一層一層往下trace
-    [mem_sort_dedup_patch call mem_patch_reg: 
](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwamem.c#L460) mem_patch_reg would return score for the merge scenario. If score > 0, then merge to mem_alnreg_t

```c
if (q->rb < p->rb && (score = mem_patch_reg(opt, bns, pac, query, q, p, &w)) > 0) { // then merge q into p
```

---

![](https://i.imgur.com/DTvcQdA.jpg)
mem_patch_reg would update the bandwith first, and
[mem_patch_reg would call bwa_gen_cigar2:
](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwamem.c#L428)
-    test potential hit merge with global alignment
```c
bwa_gen_cigar2(opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w, bns->l_pac, pac, b->qe - a->qb, query + a->qb, a->rb, b->re, &score, 0, 0);
```
l_query: b->qe - a->qb
query: query + a->qb
w: bandwidth, used to decide maximum #columns of the backtrack matrix 
-> [col=min(2w+1,qlen)](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/ksw.c#L512)
-    	print three kinds of score

```c
if (bwa_verbose >= 4) printf("* score=%d;(%d,%d)\n", score, q_s, r_s);
```

---

[bwa_gen_cigar2 call ksw_global2:](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwa.c#L167)
```c
*score = ksw_global2(l_query, query, rlen, rseq, 5, mat, o_del, e_del, o_ins, e_ins, w, n_cigar, &cigar);

```

---

### after doing merge process, mark and exclude identical hits

```c

	for (i = 0, m = 0; i < n; ++i) // exclude identical hits
		if (a[i].qe > a[i].qb) {
			if (m != i) a[m++] = a[i];
			else ++m;
		}
	n = m;
	ks_introsort(mem_ars, n, a);
	for (i = 1; i < n; ++i) { // mark identical hits
		if (a[i].score == a[i-1].score && a[i].rb == a[i-1].rb && a[i].qb == a[i-1].qb)
			a[i].qe = a[i].qb;
	}
	for (i = 1, m = 1; i < n; ++i) // exclude identical hits
		if (a[i].qe > a[i].qb) {
			if (m != i) a[m++] = a[i];
			else ++m;


```
---

## input output of [mem_patch_reg](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwamem.c#L406)

### List of All variable used in mem_patch_reg

|variable|description|type|
|------------|------------|----------------|
|mem_opt_t->w| [the maximum threshold bandwidth](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwamem.c#L426/)|int|
|mem_opt_t->mat|scoring matrix: (ATCGN)*(ATCGN):     5\*5matrix| uint8_t mat[25]|
|mem_opt_t->o_del|option|int|
|mem_opt_t->e_del|option|int|
|mem_opt_t->o_ins|option|int|
|mem_opt_t->e_ins|option|int|
|*pac|reference sequence|uint8_t|
|*query|query sequence|unit8_t|
|PATCH_MAX_R_BW|see below||
|PATCH_MIN_SC_RATIO|||
|bntseq_t->l_pac|length of referenve sequence|int64_t|
|mem_alnreg_t->rid|chr name of the reference	|int|
|mem_alnreg_t->rb|start point of the align region in reference|int64_t|
|mem_alnreg_t->re|ending point of the align region in reference	|int64_t|
|mem_alnreg_t->qb|start point of the align region in query|int|
|mem_alnreg_t->qe|end point of the align region	in query|int|
|_w|bandwidth|int|
||||
```c
#define PATCH_MAX_R_BW 0.05f
#define PATCH_MIN_SC_RATIO 0.90f
```


---

### List of All variable changed in mem_patch_reg
|variable|description|type|
|------------|------------|----------------|
|score|return value |int|
|w|band width |int|


---

### List of All variable used in mem_sort_dedup_patch

|variable|description|type|
|------------|------------|------------------|
|mem_opt_t->max_chain_gap|option|int|
|mem_opt_t->mask_level_redun|option|float|
|n|number of alignment regions|int|
|mem_alnreg_t->rid|chr name of the reference	|int|
|mem_alnreg_t->rb|start point of the align region in reference|int64_t|
|mem_alnreg_t->re|ending point of the align region in reference	|int64_t|
|mem_alnreg_t->qb|start point of the align region in query|int|
|mem_alnreg_t->qe|end point of the align region	in query|int|
|mem_alnreg_t->score|score|int|
|mem_alnreg_t-->n_comp|number of sub-alignments chained together|int|
|mem_alnreg_t->seedcov|length of regions coverged by seeds|int|
|mem_alnreg_t->sub|2nd best SW score|int|
|mem_alnreg_t->csub|SW score of a tandem hit|int|


---

### List of All variable changed in mem_sort_dedup_patch
|variable|description|type|
|------------|------------|----------------|
|mem_alnreg_t-->n_comp|number of sub-alignments chained together|int|
|mem_alnreg_t->seedcov|length of regions coverged by seeds|int|
|mem_alnreg_t->sub|2nd best SW score|int|
|mem_alnreg_t->csub|SW score of a tandem hit|int|
|mem_alnreg_t->qb|start point of the align region in query|int|
|mem_alnreg_t->truesc|true score|int|
|mem_alnreg_t->w|band width used in extension|int|
|mem_alnreg_t->qe|end point of the align region	in query|int有可能不會變|
||the aboved value change due to merge operation, if no merge, then no one would change||
|m|return value, the number of alignment after sort_dedup|int|