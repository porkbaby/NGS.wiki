# SMEM Pass Rule

### [Pass main funtion](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwamem.c#L114)
```c
static void mem_collect_intv(const mem_opt_t *opt, const bwt_t *bwt, int len, const uint8_t *seq, smem_aux_t *a)
{
	int i, k, x = 0, old_n;
	int start_width = 1;
	int split_len = (int)(opt->min_seed_len * opt->split_factor + .499);
	a->mem.n = 0;
	// first pass: find all SMEMs
	while (x < len) {
		if (seq[x] < 4) {
			x = bwt_smem1(bwt, len, seq, x, start_width, &a->mem1, a->tmpv);
			for (i = 0; i < a->mem1.n; ++i) {
				bwtintv_t *p = &a->mem1.a[i];
				int slen = (uint32_t)p->info - (p->info>>32); // seed length
				if (slen >= opt->min_seed_len)
					kv_push(bwtintv_t, a->mem, *p);
			}
		} else ++x;
	}
	// second pass: find MEMs inside a long SMEM
	old_n = a->mem.n;
	for (k = 0; k < old_n; ++k) {
		bwtintv_t *p = &a->mem.a[k];
		int start = p->info>>32, end = (int32_t)p->info;
		if (end - start < split_len || p->x[2] > opt->split_width) continue;
		bwt_smem1(bwt, len, seq, (start + end)>>1, p->x[2]+1, &a->mem1, a->tmpv);
		for (i = 0; i < a->mem1.n; ++i)
			if ((uint32_t)a->mem1.a[i].info - (a->mem1.a[i].info>>32) >= opt->min_seed_len)
				kv_push(bwtintv_t, a->mem, a->mem1.a[i]);
	}
	// third pass: LAST-like
	if (opt->max_mem_intv > 0) {
		x = 0;
		while (x < len) {
			if (seq[x] < 4) {
				if (1) {
					bwtintv_t m;
					x = bwt_seed_strategy1(bwt, len, seq, x, opt->min_seed_len, opt->max_mem_intv, &m);
					if (m.x[2] > 0) kv_push(bwtintv_t, a->mem, m);
				} else { // for now, we never come to this block which is slower
					x = bwt_smem1a(bwt, len, seq, x, start_width, opt->max_mem_intv, &a->mem1, a->tmpv);
					for (i = 0; i < a->mem1.n; ++i)
						kv_push(bwtintv_t, a->mem, a->mem1.a[i]);
				}
			} else ++x;
		}
	}
	// sort
	ks_introsort(mem_intv, a->mem.n, a->mem.a);
}
```
---
```c
mem_collect_intv(const mem_opt_t *opt, const bwt_t *bwt, int len, const uint8_t *seq, smem_aux_t *a)
```

### mem_opt_t sturcture [bwamem.h#L57](https://github.com/geniusphil/bwa_fpga/blob/507ef0d276d8f7eabd5a802694074b48ec3c2fed/bwa-0.7.17_original/bwamem.h#L57)
```c
typedef struct {
	int a, b;               // match score (a)and mismatch penalty(b)

	int o_del, e_del;
	int o_ins, e_ins;
	int pen_unpaired;       // phred-scaled penalty for unpaired reads
	int pen_clip5,pen_clip3;// clipping penalty. This score is not deducted from the DP score.
	int w;                  // band width
	int zdrop;              // Z-dropoff

	uint64_t max_mem_intv;

	int T;                  // output score threshold; only affecting output
	int flag;               // see MEM_F_* macros
	int min_seed_len;       // minimum seed length
	int min_chain_weight;
	int max_chain_extend;
	float split_factor;     // split into a seed if MEM is longer than min_seed_len*split_factor
	int split_width;        // split into a seed if its occurence is smaller than this value
	int max_occ;            // skip a seed if its occurence is larger than this value
	int max_chain_gap;      // do not chain seed if it is max_chain_gap-bp away from the closest seed
	int n_threads;          // number of threads
	int chunk_size;         // process chunk_size-bp sequences in a batch
	float mask_level;       // regard a hit as redundant if the overlap with another better hit is over mask_level times the min length of the two hits
	float drop_ratio;       // drop a chain if its seed coverage is below drop_ratio times the seed coverage of a better chain overlapping with the small chain
	float XA_drop_ratio;    // when counting hits for the XA tag, ignore alignments with score < XA_drop_ratio * max_score; only effective for the XA tag
	float mask_level_redun;
	float mapQ_coef_len;
	int mapQ_coef_fac;
	int max_ins;            // when estimating insert size distribution, skip pairs with insert longer than this value
	int max_matesw;         // perform maximally max_matesw rounds of mate-SW for each end
	int max_XA_hits, max_XA_hits_alt; // if there are max_hits or fewer, output them all
	int8_t mat[25];         // scoring matrix; mat[0] == 0 if unset
} mem_opt_t;
```

### mem_opt_t funtion [bwamem.c#L48](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwamem.c#L48)
```c
mem_opt_t *mem_opt_init()
{
	mem_opt_t *o;
	o = calloc(1, sizeof(mem_opt_t));
	o->flag = 0;
	o->a = 1; o->b = 4;
	o->o_del = o->o_ins = 6;
	o->e_del = o->e_ins = 1;
	o->w = 100;
	o->T = 30;
	o->zdrop = 100;
	o->pen_unpaired = 17;
	o->pen_clip5 = o->pen_clip3 = 5;

	o->max_mem_intv = 20;

	o->min_seed_len = 19;
	o->split_width = 10;
	o->max_occ = 500;
	o->max_chain_gap = 10000;
	o->max_ins = 10000;
	o->mask_level = 0.50;
	o->drop_ratio = 0.50;
	o->XA_drop_ratio = 0.80;
	o->split_factor = 1.5;
	o->chunk_size = 10000000;
	o->n_threads = 1;
	o->max_XA_hits = 5;
	o->max_XA_hits_alt = 200;
	o->max_matesw = 50;
	o->mask_level_redun = 0.95;
	o->min_chain_weight = 0;
	o->max_chain_extend = 1<<30;
	o->mapQ_coef_len = 50; o->mapQ_coef_fac = log(o->mapQ_coef_len);
	bwa_fill_scmat(o->a, o->b, o->mat);
	return o;
}
```

### bwt_t sturcture [bwt.h#L46](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwt.h#L46)
> 存取acumulative array, occurrence array, suffix array等資訊的資料結構
```c
typedef struct {
	bwtint_t primary; // S^{-1}(0), or the primary index of BWT
	bwtint_t L2[5]; // C(), cumulative count
	bwtint_t seq_len; // sequence length
	bwtint_t bwt_size; // size of bwt, about seq_len/4
	uint32_t *bwt; // BWT
	// occurance array, separated to two parts
	uint32_t cnt_table[256];
	// suffix array
	int sa_intv;
	bwtint_t n_sa;
	bwtint_t *sa;
} bwt_t;
```

### smem_aux_t sturcture [bwamem.c#L93](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwamem.c#L93)
```c
typedef struct {
	bwtintv_v mem, mem1, *tmpv[2];
} smem_aux_t;
```
### bwtintv_t [bwt.h#L60](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwt.h#L60)
> bi-interval of SMEM’s in suffix array
```c
typedef struct {
	bwtint_t x[3], info;
} bwtintv_t;
```

---
```c
static void mem_collect_intv(const mem_opt_t *opt, const bwt_t *bwt, int len, const uint8_t *seq, smem_aux_t *a)
{
    int i, k, x = 0, old_n;
	int start_width = 1;
	int split_len = (int)(opt->min_seed_len * opt->split_factor + .499);
	a->mem.n = 0;
}
```
### List of variable used
| Variable          | Type | Discription                                      |
|-------------------|------|--------------------------------------------------|
| i                 | int  |The start location of SA interval of the query sequence Q   initial:0                                                |
| k                 | int  | The start location of SA interval of the reversed complement of query sequence Q'   initial:0                                               |
| x                 | int  | The length of suffix array interval of the query sequence   initial:0                                                |
| old_n             | int  |number of mem found in first pass, would be used in the second pass                                                |
| start_width       | int  | min_intv for the first pass initial:1                                                |
| split_len         | int  | `opt->min_seed_len * opt->split_factor + .499`   |
| opt->min_seed_len | int  | minimum seed length default:19                   |
| opt->split_factor | int  | split into a seed if MEM is longer than min_seed_len*split_factor default:1.5 |
| a->mem.n          | int  | number of mem has been found initial:0                                                |
| slen              | int  | `(uint32_t)p->info - (p->info>>32);` seed length |

---
## First Pass: find all SMEMs [bwamem.c#L120](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwamem.c#L120)
```c
while (x < len) {
    if (seq[x] < 4) {
    x = bwt_smem1(bwt, len, seq, x, start_width, &a->mem1, a->tmpv);
        for (i = 0; i < a->mem1.n; ++i) {
            bwtintv_t *p = &a->mem1.a[i];
            int slen = (uint32_t)p->info - (p->info>>32); // seed length
            if (slen >= opt->min_seed_len)
			    kv_push(bwtintv_t, a->mem, *p);
		}
	} else ++x;
}
```

### bwt_smem1 [bwt.c#L353](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwt.c#L353)
```c
int bwt_smem1(const bwt_t *bwt, int len, const uint8_t *q, int x, int min_intv, bwtintv_v *mem, bwtintv_v *tmpvec[2])
{
	return bwt_smem1a(bwt, len, q, x, min_intv, 0, mem, tmpvec);
}
```
### List of bwt_smem1 variable used
| Variable              | Type           | Discription |
|-----------------------|----------------|-------------|
| bwt_t                 | const          | *bwt        |
| len                   | int            |   query length          |
| \*q                   | const uint8_t  |   query          |
| x                     | int            |   start poistion to perform SMEM algorithm           |
| min_intv              | int            |    min value of x[2]         |
| bwtintv_v \*mem       | int            |   store found MEMS           |
| [bwtintv_v \*tmpvec[2]](https://github.com/geniusphil/bwa_fpga/blob/507ef0d276d8f7eabd5a802694074b48ec3c2fed/bwa-0.7.17_original/bwamem_extra.c#L19) | int            | temporary arrays |

### kv_push [kvec.h#L75](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/kvec.h#L75)
> generic dynamic array
```c
#define kv_push(type, v, x) do {									
		if ((v).n == (v).m) {										
			(v).m = (v).m? (v).m<<1 : 2;							
			(v).a = (type*)realloc((v).a, sizeof(type) * (v).m); 
		}															
		(v).a[(v).n++] = (x);										
} while (0)
```

---
## Second Pass: find MEMs inside a long SMEM [bwamem.c#L132](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwamem.c#L132)
```c
old_n = a->mem.n;
for (k = 0; k < old_n; ++k) {
    bwtintv_t *p = &a->mem.a[k];
    int start = p->info>>32, end = (int32_t)p->info;
    if (end - start < split_len || p->x[2] > opt->split_width) continue;
        bwt_smem1(bwt, len, seq, (start + end)>>1, p->x[2]+1, &a->mem1, a->tmpv);
        for (i = 0; i < a->mem1.n; ++i)
            if ((uint32_t)a->mem1.a[i].info - (a->mem1.a[i].info>>32) >= opt->min_seed_len)
                kv_push(bwtintv_t, a->mem, a->mem1.a[i]);
}
```
### List of variable used
| Variable          | Type | Discription                                      |
|-------------------|------|--------------------------------------------------|
| start             | int  | p->info>>32                                      |
| end               | int  | (int32_t)p->info                                 |
| opt->split_width  | int  | split into a seed if its occurence is smaller than this value; default:10 |

```c
if ((uint32_t)a->mem1.a[i].info - (a->mem1.a[i].info>>32) >= opt->min_seed_len) // min_seed_len default:19
```

---
## Third Pass: LAST-like [bwamem.c#L143](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwamem.c#L143)
```c
if (opt->max_mem_intv > 0) {
    x = 0;
    while (x < len) {
        if (seq[x] < 4) {
            if (1) {
                bwtintv_t m;
                x = bwt_seed_strategy1(bwt, len, seq, x, opt->min_seed_len, opt->max_mem_intv, &m);
                if (m.x[2] > 0) kv_push(bwtintv_t, a->mem, m);
			} else { // for now, we never come to this block which is slower
                x = bwt_smem1a(bwt, len, seq, x, start_width, opt->max_mem_intv, &a->mem1, a->tmpv);
                for (i = 0; i < a->mem1.n; ++i)
                    kv_push(bwtintv_t, a->mem, a->mem1.a[i]);
			}
		} else ++x;
	}
}
```

### bwt_seed_strategy1 [bwt.c#L358](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwt.c#L358)
```c
int bwt_seed_strategy1(const bwt_t *bwt, int len, const uint8_t *q, int x, int min_len, int max_intv, bwtintv_t *mem)
{
	int i, c;
	bwtintv_t ik, ok[4];

	memset(mem, 0, sizeof(bwtintv_t));
	if (q[x] > 3) return x + 1;
	bwt_set_intv(bwt, q[x], ik); // the initial interval of a single base
	for (i = x + 1; i < len; ++i) { // forward search
		if (q[i] < 4) { // an A/C/G/T base
			c = 3 - q[i]; // complement of q[i]
			bwt_extend(bwt, &ik, ok, 0);
			if (ok[c].x[2] < max_intv && i - x >= min_len) {
				*mem = ok[c];
				mem->info = (uint64_t)x<<32 | (i + 1);
				return i + 1;
			}
			ik = ok[c];
		} else return i + 1;
	}
	return len;
}
```
### List of variable used
| Variable          | Type          | Discription                         |
|-------------------|---------------|-------------------------------------|
| bwt_t             | const         | \*bwt                               |
| len               | int           |         query length                            |
| \*q               | const uint8_t |          query                           |
| x                 | int           |          start poistion to perform SMEM                           |
| min_len           | int           |          opt->min_seed_len                           |
| max_intv          | int           |           opt->max_mem_intv                          |
| bwtinv_t          | int           | \*mem                               |
   | opt->max_mem_intv |   int            | default:20|

### bwt_set_intv [bwt.h#L80](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwt.h#L80)
```clike=
#define bwt_set_intv(bwt, c, ik) ((ik).x[0] = (bwt)->L2[(int)(c)]+1, (ik).x[2] = (bwt)->L2[(int)(c)+1]-(bwt)->L2[(int)(c)], (ik).x[1] = (bwt)->L2[3-(c)]+1, (ik).info = 0)
```

### bwt_extend [bwt.c#L262](https://github.com/lh3/bwa/blob/5961611c358e480110793bbf241523a3cfac049b/bwt.c#L262)
```c
void bwt_extend(const bwt_t *bwt, const bwtintv_t *ik, bwtintv_t ok[4], int is_back)
{
	bwtint_t tk[4], tl[4];
	int i;
	bwt_2occ4(bwt, ik->x[!is_back] - 1, ik->x[!is_back] - 1 + ik->x[2], tk, tl);
	for (i = 0; i != 4; ++i) {
		ok[i].x[!is_back] = bwt->L2[i] + 1 + tk[i];
		ok[i].x[2] = tl[i] - tk[i];
	}
	ok[3].x[is_back] = ik->x[is_back] + (ik->x[!is_back] <= bwt->primary && ik->x[!is_back] + ik->x[2] - 1 >= bwt->primary);
	ok[2].x[is_back] = ok[3].x[is_back] + ok[3].x[2];
	ok[1].x[is_back] = ok[2].x[is_back] + ok[2].x[2];
	ok[0].x[is_back] = ok[1].x[is_back] + ok[1].x[2];
}
```
ok[4]: calculate all 4 possibilities (ATCG), but just return one to ik~~
(need to count four possibilities is because the data structure is bucket, so the occ count of A would be related to occ count of C)
### List of variable used
| Variable          | Type          | Discription                         |
|-------------------|---------------|-------------------------------------|
| bwt_t             | const         | \*bwt                               |
| bwtintv_t         | const         | \*ik                                |
| bwtintv_t         | const         | ok[4]                               |
| is_back           | int           |          forward search(is_back=0) or backward search(is_back=1)                           |

### bwtint_t [bwt.h#L44](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwt.h#L44)
```c
typedef uint64_t bwtint_t;
```

### bwt_2occ4 [bwt.h#L107](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwt.h#L107)
```c
void bwt_2occ4(const bwt_t *bwt, bwtint_t k, bwtint_t l, bwtint_t cntk[4], bwtint_t cntl[4]);
```


### bwa_smem1a [bwt.c#L289](https://github.com/lh3/bwa/blob/5961611c358e480110793bbf241523a3cfac049b/bwt.c#L289)
```c
// NOTE: $max_intv is not currently used in BWA-MEM
int bwt_smem1a(const bwt_t *bwt, int len, const uint8_t *q, int x, int min_intv, uint64_t max_intv, bwtintv_v *mem, bwtintv_v *tmpvec[2])
{
	int i, j, c, ret;
	bwtintv_t ik, ok[4];
	bwtintv_v a[2], *prev, *curr, *swap;

	mem->n = 0;
	if (q[x] > 3) return x + 1;
	if (min_intv < 1) min_intv = 1; // the interval size should be at least 1
	kv_init(a[0]); kv_init(a[1]);
	prev = tmpvec && tmpvec[0]? tmpvec[0] : &a[0]; // use the temporary vector if provided
	curr = tmpvec && tmpvec[1]? tmpvec[1] : &a[1];
	bwt_set_intv(bwt, q[x], ik); // the initial interval of a single base
	ik.info = x + 1;

	for (i = x + 1, curr->n = 0; i < len; ++i) { // forward search
		if (ik.x[2] < max_intv) { // an interval small enough
			kv_push(bwtintv_t, *curr, ik);
			break;
		} else if (q[i] < 4) { // an A/C/G/T base
			c = 3 - q[i]; // complement of q[i]
			bwt_extend(bwt, &ik, ok, 0);
			if (ok[c].x[2] != ik.x[2]) { // change of the interval size
				kv_push(bwtintv_t, *curr, ik);
				if (ok[c].x[2] < min_intv) break; // the interval size is too small to be extended further
			}
			ik = ok[c]; ik.info = i + 1;
		} else { // an ambiguous base
			kv_push(bwtintv_t, *curr, ik);
			break; // always terminate extension at an ambiguous base; in this case, i<len always stands
		}
	}
	if (i == len) kv_push(bwtintv_t, *curr, ik); // push the last interval if we reach the end
	bwt_reverse_intvs(curr); // s.t. smaller intervals (i.e. longer matches) visited first
	ret = curr->a[0].info; // this will be the returned value
	swap = curr; curr = prev; prev = swap;

	for (i = x - 1; i >= -1; --i) { // backward search for MEMs
		c = i < 0? -1 : q[i] < 4? q[i] : -1; // c==-1 if i<0 or q[i] is an ambiguous base
		for (j = 0, curr->n = 0; j < prev->n; ++j) {
			bwtintv_t *p = &prev->a[j];
			if (c >= 0 && ik.x[2] >= max_intv) bwt_extend(bwt, p, ok, 1);
			if (c < 0 || ik.x[2] < max_intv || ok[c].x[2] < min_intv) { // keep the hit if reaching the beginning or an ambiguous base or the intv is small enough
				if (curr->n == 0) { // test curr->n>0 to make sure there are no longer matches
					if (mem->n == 0 || i + 1 < mem->a[mem->n-1].info>>32) { // skip contained matches
						ik = *p; ik.info |= (uint64_t)(i + 1)<<32;
						kv_push(bwtintv_t, *mem, ik);
					}
				} // otherwise the match is contained in another longer match
			} else if (curr->n == 0 || ok[c].x[2] != curr->a[curr->n-1].x[2]) {
				ok[c].info = p->info;
				kv_push(bwtintv_t, *curr, ok[c]);
			}
		}
		if (curr->n == 0) break;
		swap = curr; curr = prev; prev = swap;
	}
	bwt_reverse_intvs(mem); // s.t. sorted by the start coordinate

	if (tmpvec == 0 || tmpvec[0] == 0) free(a[0].a);
	if (tmpvec == 0 || tmpvec[1] == 0) free(a[1].a);
	return ret;
}
```