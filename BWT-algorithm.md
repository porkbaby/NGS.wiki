# BWT algorithm
## suffix array
#### methods: see wiki
(https://en.wikipedia.org/wiki/Suffix_array)
]![](https://i.imgur.com/piyLRdB.jpg)
#### suffix array of GATGCGAGAGATG for demonstration.
![](https://i.imgur.com/tewJB3b.png)

## Burrows-Wheeler transform
replace the whole suffix by the preceding letter.
rows with the numbers: the position of BWT in the original sequence.
![](https://i.imgur.com/uLZQhzp.png)
## key concept: suffixes still sorted!!!
![](https://i.imgur.com/fnvEfoC.png)

### backward search of GAGA demo
-    first **reverse the query** (find A first(A-> G ->A ->G )) in favor of the preceeding lemma
![](https://i.imgur.com/hSMYRQ7.jpg)
### how to record the BWT? Occurance array(Occ[][])
### how to record sorted text? culmulated array(L[5])
### use Occ[][] and L[5] to find the next interval

![](https://i.imgur.com/Kkip6Yx.jpg)
[L2[] corresponding code](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwt.h#L48)
```c=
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
### Result: GAGA appear in position 5 and 7
G A T G C G A **G A G A** T G
G A T G C **G A G A** G A T G
![](https://i.imgur.com/A64oynq.jpg)

## CODE description
### [bwt_extend()](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwt.c#L262) :  extend one base pair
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
![](https://i.imgur.com/Kkip6Yx.jpg)
variables:
|variables|description |
|:-------:|:-:|
|is_back|forward or backward extension|
|tk[0]|Occ(A,7-1)|
|tk[1]|Occ(T,7-1) no use|
|tl[0]|Occ(A,10)|
|tl[1]|Occ(T,10) no use |
|ik->x[!is_back] - 1|7|
|ik->x[!is_back] - 1+ik->x[2]|10|


ps.  tk-tl = interval size
-    call bwt_2occ4 to set tk[4], tl[4] (Occ)


### Example :Backward Extension(is_back=1)

Reference Genome : GATGCGAGAGATG
Reverse Complement : CATCTCTCGCATC
Query Sequence : GAGA
Q':CTCT
#### In real implementation, we would concatenate the ref and reverse complement, and find the intervals of both Q and Q'

---
#### sequence after concatenation: GATGCGAGAGATGCATCTCTCGCATC$
 0 26: $
 1  6: AGAGATGCATCTCTCGCATC$
 2  8: AGATGCATCTCTCGCATC$
 3 23: ATC$
 4 14: ATCTCTCGCATC$
 5 10: ATGCATCTCTCGCATC$
 6  1: ATGCGAGAGATGCATCTCTCGCATC$
 7 25: C$
 8 22: CATC$
 9 13: CATCTCTCGCATC$
10  4: CGAGAGATGCATCTCTCGCATC$
11 20: CGCATC$
12 18: CTCGCATC$
13 16: CTCTCGCATC$
14  5: GAGAGATGCATCTCTCGCATC$
15  7: GAGATGCATCTCTCGCATC$
16  9: GATGCATCTCTCGCATC$
17  0: GATGCGAGAGATGCATCTCTCGCATC$
18 21: GCATC$
19 12: GCATCTCTCGCATC$
20  3: GCGAGAGATGCATCTCTCGCATC$
21 24: TC$
22 19: TCGCATC$
23 17: TCTCGCATC$
24 15: TCTCTCGCATC$
25 11: TGCATCTCTCGCATC$
26  2: TGCGAGAGATGCATCTCTCGCATC$
- `k` : the start location of suffix array interval of query sequence `Q`
- `l` : the start location of suffix array interval of query sequence `Q'` (the reverse complement of `Q`)
- `s` : the length of suffix array interval of the query sequence

|Iteration|k  |l  |s  |Q   |Q'  |
|:-------:|:-:|:-:|:-:|:---|:---|
|1        |1 |21 |6  |A   |T   |
|2        |14 |12 |4  |GA  |CT  |
|3        |1 |23  |2  |AGA |TCT |
|4        |14  |23  |2  |GAGA|CTCT|


---

setting **k** and **s** values (for forward extension, this would setting the **l** and **s** values)
```c
	for (i = 0; i != 4; ++i) {
		ok[i].x[!is_back] = bwt->L2[i] + 1 + tk[i];
		ok[i].x[2] = tl[i] - tk[i];
	}
```

|variables|values |description|
|:-------:|:-:|:-:|
|ok[0].x[!is_back]|1|new **k** values when extend A|
|ok[0].x[2]|2|new **s** values whenextend A|
|ok[1].x[!is_back]|//|new **k** values whenextend T(not use)|
|ok[1].x[2]|//|new **s** values whenextend T(not use)|


---

setting **l** values (for forward extension, this would setting the **k** values)

```
        ok[3].x[is_back] = ik->x[is_back] + (ik->x[!is_back] <= bwt->primary && ik->x[!is_back] + ik->x[2] - 1 >= bwt->primary);
	ok[2].x[is_back] = ok[3].x[is_back] + ok[3].x[2];
	ok[1].x[is_back] = ok[2].x[is_back] + ok[2].x[2];
	ok[0].x[is_back] = ok[1].x[is_back] + ok[1].x[2];
```
|variables|description|
|:-------:|:-:|
|ok[0].x[is_back]|new **l** values when extend A|
|ok[1].x[is_back]|new **l** values whenextend T(not use)|
### [bwt_2occ4](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwt.c#L189)
called by bwt_extend()
```
	bwt_2occ4(bwt, ik->x[!is_back] - 1, ik->x[!is_back] - 1 + ik->x[2], tk, tl);
```
setting the **cntk[4]/Occ(A,7-1)** and **cntl[4]/Occ(A,10)** by **ik->x[!is_back] - 1/7** and **ik->x[!is_back] - 1 + ik->x[2]/10**
that is, calculate  Occ() by the previous positon
![](https://i.imgur.com/Kkip6Yx.jpg)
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