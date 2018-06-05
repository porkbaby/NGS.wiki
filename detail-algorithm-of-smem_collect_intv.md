# [detail algorithm of smem_collect_intv](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L132)

## mem_collect_intv
```c
static void mem_collect_intv(const mem_opt_t *opt, const bwt_t *bwt, int len, const uint8_t *seq, smem_aux_t *a)
```
### initialization some variable
```c=
	int i, k, x = 0, old_n;
	int start_width = 1;
	int split_len = (int)(opt->min_seed_len * opt->split_factor + .499);
	a->mem.n = 0; 
```    
### first pass: find all SMEMs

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
-   find the match interval and stored in mem1(dividing the query into manty short segment, and find the seeds for each segments)
```c
x = bwt_smem1(bwt, len, seq, x, start_width, &a->mem1, a->tmpv)
```

-    filter out the seed which  are too short, and store in mem
o->min_seed_len = 19;
```c
if (slen >= opt->min_seed_len)
     kv_push(bwtintv_t, a->mem, *p);
```
-    update x (++x or use the output of bwt_smem1), and do the loop(perform smem1) again
        -    ![](https://i.imgur.com/lvw0liR.jpg)
### second pass: find MEMs inside a long SMEM

-    1if the seed is short enough or the length of inteval is long enough then not do this block
```c
if (end - start < split_len || p->x[2] > opt->split_width) continue;
```
split_len = (int)(opt->min_seed_len * opt->split_factor + .499);~about 28
o->split_width = 10;
-    set min_intv = p->x[2]+1(because we don't want to search to the exhausted extent, 不要那麼極致) and collect potential SMEMs covering position (start + end)>>1(seacrh form the middle of the long seed), store in mem1
```c
		bwt_smem1(bwt, len, seq, (start + end)>>1, p->x[2]+1, &a->mem1, a->tmpv);//set min_intv = p->x[2]+1
```

-    check the seed length and store into the mem
o->min_seed_len = 19;
```c
if ((uint32_t)a->mem1.a[i].info - (a->mem1.a[i].info>>32) >= opt->min_seed_len)
	kv_push(bwtintv_t, a->mem, a->mem1.a[i]);//push a->mem1.a[i] into a->mem
```
### third pass: LAST-like
#### perform bwt_seed_strategy1, "else" block would never enter
```c=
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
#### [bwt_seed_strategy1](https://github.com/lh3/bwa/blob/f090f93460a0379d78a97bfa6133bae5bc8283a6/bwt.c#L358)
```c=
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
-    only forward search
-    if satisfy the SMEM criteria(see below), then push mem
            ```c
            ok[c].x[2] < max_intv && i - x >= min_len
            ```
            ok[c].x[2] < max_intv: should not match at too many points
            i - x >= min_len: seed should not be too short
-    otherwise update ik, and extend again
        ```c
         ik = ok[c];
        ```
-    not an A/C/G/T base (N) -->return position
        ```c
         else return i + 1;
     ```

### sort
```c
	ks_introsort(mem_intv, a->mem.n, a->mem.a);
```
## [bwt_smem1a](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.c#L289)
collect potential SMEMs covering position _x_ and store them in _mem

Return **the end of** the **longest** exact match starting from _x_
```c
int bwt_smem1a(const bwt_t *bwt, int len, const uint8_t *q, int x, int , uint64_t max_intv, bwtintv_v *mem, bwtintv_v *tmpvec[2])
```

bwtintv_v a[2], *prev, *curr, *swap;
curr: all bi-interval set 
mem: SMEM
### forward search:
```c
for (i = x + 1, curr->n = 0; i < len; ++i) { // forward search
```
- would complement the query first!!!(since forward extension use Q' to do extension, whereas backward uses Q, in order to make the direction consistent(right to left)
```c
c = 3 - q[i]; // 'C'omplement of q[i]
```
#### EX: when query = ACTT
##### Forward Extension
|Iteration|k  |l  |s  |Q   |Q'  |
|:-------:|:-:|:-:|:-:|:---|:---|
|1        |1  |17 |6  |A   |T   |
|2        |3  |15 |2  |AC  |GT  |
|3        |3  |5  |2  |ACT |AGT |
|4        |3  |1  |2  |ACTT|AAGT|
##### Backward Extension
|Iteration|k  |l  |s  |Q   |Q'  |
|:-------:|:-:|:-:|:-:|:---|:---|
|1        |17 |1  |6  |T   |A   |
|2        |21 |1  |2  |TT  |AA  |
|3        |10 |1  |2  |CTT |AAG |
|4        |3  |1  |2  |ACTT|AAGT|




![](https://i.imgur.com/X1lvmCZ.jpg)

### backward search:
##### decreasing x to do backward search iteratively 
![](https://i.imgur.com/omOSUEE.jpg)

![](https://i.imgur.com/oYdped4.jpg)


## bwt_smem1
set max_intv = 0
```=
int bwt_smem1(const bwt_t *bwt, int len, const uint8_t *q, int x, int min_intv, bwtintv_v *mem, bwtintv_v *tmpvec[2])
{
	return bwt_smem1a(bwt, len, q, x, min_intv, 0, mem, tmpvec);//first set max_intv = 0!!
}
```


## data structure
### smem_aux_t
```c=
typedef struct {
	bwtintv_v mem, mem1, *tmpv[2];
} smem_aux_t;
```
mem: real bi-intervals sets
mem1: buffer
*tmpv[2]: the [bwt_extend would use the temporary vector to initiate the prev and curr if provided by smem_aux_t:](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.c#L299)
```c
	prev = tmpvec && tmpvec[0]? tmpvec[0] : &a[0]; 
	curr = tmpvec && tmpvec[1]? tmpvec[1] : &a[1];
```
###  bwtintv_v
```c=
typedef struct { size_t n, m; bwtintv_t *a; } bwtintv_v;
```
vector container of bwtintv_t

### bwtintv_t
```c=
typedef struct {
	bwtint_t x[3], info;
} bwtintv_t;
```
```C=
typedef uint64_t bwtint_t;
```
-   x[0]: k : The start location of SA interval of the query sequence Q
-   x[1]: l : The start location of SA interval of the reversed complement of query sequence Q'
-   x[2]: s : The length of suffix array interval of the query sequence
-    info:
        -    first half of 32 bits: start position of the query sequence
        -    second half of 32 bits: end position of the query sequence
-    see [BWA-Bi-interval-Extension-Demo](https://hackmd.io/s/HJEStpRaG#BWA-Bi-interval-Extension-Demo)
### [bwt_extend()](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwt.c#L262)
-    call bwt_2occ4 to set tk[4], tl[4] 
-    ok[4]: calculate all 4 possibilities (ATCG), but just return one to ik~~ (need to count four possibilities is because the data structure is bucket, so the occ count of A would be related to occ count of C)
-    tk[0]: Occ(A,7-1)
-    tk[1]: Occ(T,7-1) (would not be used XD)
-    tl[0]: Occ(A,10), that is, tk-tl = interval size (not equal to the edfinition od the l in bi-interval!!!!!)
-    ik->x[!is_back] - 1: 7
-    ik->x[!is_back] - 1+ik->x[2]: 10
-    extend one base pair
![](https://i.imgur.com/Kkip6Yx.jpg)
![](https://i.imgur.com/hSMYRQ7.jpg)

```c=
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
ps.bwt->primary; // S^{-1}(0), or the primary index of BWT???
##### Example :Backward Extension(is_back=1)
|Iteration|k  |l  |s  |Q   |Q'  |
|:-------:|:-:|:-:|:-:|:---|:---|
|1        |17 |1  |6  |T   |A   |
|2        |21 |1  |2  |TT  |AA  |
|3        |10 |1  |2  |CTT |AAG |
|4        |3  |1  |2  |ACTT|AAGT|
setting **k** and **s** values (the code is identical to yellow highlight in the figure below)
```c
for (i = 0; i != 4; ++i) {
    ok[i].x[!is_back] = bwt->L2[i] + 1 + tk[i];
    ok[i].x[2] = tl[i] - tk[i];
}
```
![](https://i.imgur.com/Kkip6Yx.jpg)
setting **l** values (unsolved)
```
    ok[3].x[is_back] = ik->x[is_back] + (ik->x[!is_back] <= bwt->primary && ik->x[!is_back] + ik->x[2] - 1 >= bwt->primary);
ok[2].x[is_back] = ok[3].x[is_back] + ok[3].x[2];
ok[1].x[is_back] = ok[2].x[is_back] + ok[2].x[2];
ok[0].x[is_back] = ok[1].x[is_back] + ok[1].x[2];
```

### [bwt_2occ4](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwt.c#L189)
called by bwt_extend()
```
bwt_2occ4(bwt, ik->x[!is_back] - 1, ik->x[!is_back] - 1 + ik->x[2], tk, tl);
```
setting the **cntk[4]/Occ(A,7-1)** and **cntl[4]/Occ(A,10)** by **ik->x[!is_back] - 1/7** and **ik->x[!is_back] - 1 + ik->x[2]/10**
that is, calculate  Occ() by the previous positon

```c=
// an analogy to bwt_occ4() but more efficient, requiring k <= l
void bwt_2occ4(const bwt_t *bwt, bwtint_t k, bwtint_t l, bwtint_t cntk[4], bwtint_t cntl[4])
{
bwtint_t _k, _l;
_k = k - (k >= bwt->primary);
_l = l - (l >= bwt->primary);
if (_l>>OCC_INTV_SHIFT != _k>>OCC_INTV_SHIFT || k == (bwtint_t)(-1) || l == (bwtint_t)(-1)) {
    bwt_occ4(bwt, k, cntk);
    bwt_occ4(bwt, l, cntl);
} else {
    bwtint_t x, y;
    uint32_t *p, tmp, *endk, *endl;
    k -= (k >= bwt->primary); // because $ is not in bwt
    l -= (l >= bwt->primary);
    p = bwt_occ_intv(bwt, k);
    memcpy(cntk, p, 4 * sizeof(bwtint_t));
    p += sizeof(bwtint_t); // sizeof(bwtint_t) = 4*(sizeof(bwtint_t)/sizeof(uint32_t))
    // prepare cntk[]
    endk = p + ((k>>4) - ((k&~OCC_INTV_MASK)>>4));
    endl = p + ((l>>4) - ((l&~OCC_INTV_MASK)>>4));
    for (x = 0; p < endk; ++p) x += __occ_aux4(bwt, *p);
    y = x;
    tmp = *p & ~((1U<<((~k&15)<<1)) - 1);
    x += __occ_aux4(bwt, tmp) - (~k&15);
    // calculate cntl[] and finalize cntk[]
    for (; p < endl; ++p) y += __occ_aux4(bwt, *p);
    tmp = *p & ~((1U<<((~l&15)<<1)) - 1);
    y += __occ_aux4(bwt, tmp) - (~l&15);
    memcpy(cntl, cntk, 4 * sizeof(bwtint_t));
    cntk[0] += x&0xff; cntk[1] += x>>8&0xff; cntk[2] += x>>16&0xff; cntk[3] += x>>24;
    cntl[0] += y&0xff; cntl[1] += y>>8&0xff; cntl[2] += y>>16&0xff; cntl[3] += y>>24;
}
}
```
#### __occ_aux4
```c
#define __occ_aux4(bwt, b)											\
((bwt)->cnt_table[(b)&0xff] + (bwt)->cnt_table[(b)>>8&0xff]		\
 + (bwt)->cnt_table[(b)>>16&0xff] + (bwt)->cnt_table[(b)>>24])
```
### [bwt_set_intv](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwt.h#L80)
use the base c(ATCG) set the initial interval(ik value) (would be equal to the indx of culmulated array)
```c
#define bwt_set_intv(bwt, c, ik) ((ik).x[0] = (bwt)->L2[(int)(c)]+1, (ik).x[2] = (bwt)->L2[(int)(c)+1]-(bwt)->L2[(int)(c)], (ik).x[1] = (bwt)->L2[3-(c)]+1, (ik).info = 0)
```
## Note
### Three condition of SMEM
-    exact match
-    no match could be extended in either direction
-    [a SMEM should not be contained in another SMEM](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.c#L333)
## Question
-    why third pass??
-    why forward search need to reverse complent