Code trace for the logout file-worker1
===

# [Sample of log file](https://github.com/geniusphil/bwa_fpga/issues/10)

Use read ERR194147.705955640'/1 in [Test2] Whole Chip level - alignment as an example

```

=====> Processing read 'ERR194147.705955640'/1 <=====
* fraction of repetitive seeds: 0.000
* Found CHAIN(0): n=2; weight=101	20;20;0,90(chr21:5044300-5044700:+91)	101;101;0,90(chr21:5044300-5044700:+91)
* ---> Processing chain(0) <---
** ---> Extending from seed(1) [101;0,90] @ chr21:5044300-5044700 <---
*** Added alignment region: [0,101) <=> [90,191); score=101; {left,right}_bandwidth={100,100}
** Seed(0) [20;0,90] is almost contained in an existing alignment [0,101) <=> [90,191)
* 1 chains remain after removing duplicated chains
** 101, [0,101) <=> [90,191)
```

# Describe the log file line by line

## [Line 1](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1180)
```
=====> Processing read 'ERR194147.705955640'/1 <=====
```

In function ```worker1```

| data | code structure | description |
| -------- | ---------------| -------- |
| 'ERR194147.705955640'/1 | worker_t->bseq1_t[i].name |read name|

## [Line 2](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L311)



```
* fraction of repetitive seeds: 0.000
```
In function ```mem_chain```

| data | code structure | description |
| -------- | ---------------| -------- |
| 0.000 | ```(float)l_rep / len``` | the ratio of(repetitive seeds length)???/(the query length) |



## [Line 3](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L239)
```
* Found CHAIN(0): n=2; weight=101	20;20;0,90(chr21:5044300-5044700:+91)	101;101;0,90(chr21:5044300-5044700:+91)
```

```c
printf("* Found CHAIN(%d): n=%d; weight=%d", i, p->n, mem_chain_weight(p)

"\t%d;%d;%d,%ld(%s:%c%ld)", p->seeds[j].score, p->seeds[j].len, p->seeds[j].qbeg, (long)p->seeds[j].rbeg, bns->anns[p->rid].name, "+-"[is_rev], (long)(pos - bns->anns[p->rid].offset) + 1);
```

In function ```mem_print_chain```

Print all the chains and list the details of all the seeds in every chain



| data value | code structure | description |
| ------ | -------| ----------------- |
| CHAIN(0)| ```i``` (i = 0;i < mem_chain_v->n, i++)| chain index |
| n=2| ```mem_chain_t->n```| number of seed in chain[i] |
| weight=101 | ```mem_chain_weight(mem_chain_t)``` | mem chain weight ?? |
| 20 | ```mem_chain_t->seeds[j].score``` | score of seed[j]|
| 20 | ```mem_chain_t->seeds[j].len``` | length of seed [j] |
| 0 | ``` mem_chain_t->seeds[j].qbeg``` | the starting point of seed in query |
| 90 | ```(long)mem_chain_t->seeds[j].rbeg``` | the starting point of seed[j] in ref|
| chr21:5044300-5044700 | ```bns->anns[mem_chain_t->rid].name``` | reference chr name in annotation file!!|
| + | ```"+-"[is_rev]``` | "+" or "-" reverse read or not |
| 91 | ```(long)(pos - bns->anns[mem_chain_t->rid].offset) + 1)``` | length of chain[i] |


---
### Relative data structure

![](https://i.imgur.com/urGftMd.png)


### [*struct mem_chain_v*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L183)


vector of mem_chain_t
```c
typedef struct { size_t n, m; mem_chain_t *a;  } mem_chain_v;
```
n: length of vector
m: maximum length of vector
a: vector of ```mem_chain_t```

### [*struct mem_chain_t*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L180)

details of a chain

```c
typedef struct {
	int n, m, first, rid;
    // n:seed number
    // m:max seed number
    // first:position of first chain use in filtering 第一個不用丟
    // rid: indicate which of the ann sequence  this chain exist in, that is, the reference id!!!
	uint32_t w:29, kept:2, is_alt:1;
	float frac_rep;
	int64_t pos;
	mem_seed_t *seeds;
} mem_chain_t;
```
### [*struct mem_seed_t*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L171)

details of seed

```c
typedef struct {
	int64_t rbeg;//the starting point of seed in ref
	int32_t qbeg, len;//the starting point of seed in read
	int score;
} mem_seed_t; // unaligned memory

```
![](https://i.imgur.com/QReMlhA.png)

## [line 4](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1068)
```
* ---> Processing chain(0) <---
```
In function ```mem_align1_core```.

Processing one chain.

| data value| code structure |range| description |
| ------ | -------| ---------------|-- |
| 0| ```i``` | i = 0 to number of chains(```mem_chain_v->n```) |Processing chain one by one, calling function ```mem_chain2aln```(SW algorithm)|


## [line 5](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L714)



```
** ---> Extending from seed(1) [101;0,90] @ chr21:5044300-5044700 <---
```
```c
printf("** ---> Extending from seed(%d) [%ld;%ld,%ld] @ %s <---\n", k, (long)s->len, (long)s->qbeg, (long)s->rbeg, bns->anns[c->rid].name);
```
In function ```mem_chain2aln```

Do the left or right extension

| data value| code structure | description |
| ------ | -------| ---------------|
|1| ```k``` (k = mem_chain_t->n - 1; k >= 0; --k) |Extending seed from the last seed  to the first seed |
|101| ```mem_seed_t->len``` |length of the seed|
| 0| ```mem_seed_t->qbeg```  |the starting point of seed in query |
|90| ```mem_seed_t->rbeg``` |the starting point of seed in ref|
|chr21:5044300-5044700 | ```bns->anns\[c->rid].name``` |reference chr name in annotation file!! |


## [line 6](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L772)

in function ```mem_chain2aln```

Show the result after left/right/local extension

```
*** Added alignment region: [0,101) <=> [90,191); score=101; {left,right}_bandwidth={100,100}
```

```c
printf("*** Added alignment region: [%d,%d) <=> [%ld,%ld); score=%d; {left,right}_bandwidth={%d,%d}\n", a->qb, a->qe, (long)a->rb, (long)a->re, a->score, aw[0], aw[1]);
```
| data value| code structure    | description |
| ------ | ---------------------| -------------|
|0| ```mem_alnreg_t->qb``` |the starting point of seed in query |
|101| ```mem_alnreg_t->qe``` |the ending point of seed in query|
|90| ```mem_alnreg_t->rb``` |the starting point of seed in ref|
|191| ```mem_alnreg_t->re``` |the ending point of seed in ref|
|101| ```mem_alnreg_t->score``` |alignment score|
|100| ```aw[0]``` |left bandwidth used in extension|
|100| ```aw[1]``` |right bandwidth used in extension|


## [line 7](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L690)


```
** Seed(0) [20;0,90] is almost contained in an existing alignment [0,101) <=> [90,191)

```
```c
printf(** Seed(%d) [%ld;%ld,%ld] is almost contained in an existing alignment [%d,%d) <=> [%ld,%ld)\n",k, (long)s->len, (long)s->qbeg, (long)s->rbeg, av->a[i].qb, av->a[i].qe, (long)av->a[i].rb, (long)av->a[i].re);
```

in function ```mem_chain2aln```

The seed is (almost) contained in an existing alignment; further testing is needed to confirm it is not leading to a different aln
so check overlapping seeds in the same chain 




| data value| code structure    | description |
| ------ | ---------------------| -------------|
|0|  ```k``` (k = mem_chain_t->n - 1; k >= 0; --k) |seed[k] |
|20| ```seed[k]->len``` |the len of current seed |
|0| ```seed[k]->qbeg``` |the starting point of current seed in ref|
|90| ```seed[k]->rbeg``` |the starting point of current seed in read|
|0| ```mem_alnreg_v->a[i].qb``` |[qb,qe): query sequence in the alignment|
|101| ```mem_alnreg_v->a[i]->qe``` |[qb,qe): query sequence in the alignment|
|90| ```mem_alnreg_v->a[i]->rb``` |[rb,re): reference sequence in the alignment|
|191| ```mem_alnreg_v->a[i]->re``` |[rb,re): reference sequence in the alignment|

![](https://i.imgur.com/inVk77M.png)
## [line 8](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1075)



```c
* 1 chains remain after removing duplicated chains
```

```c
("* %ld chains remain after removing duplicated chains\n", regs.n)
```
In function ```mem_align1_core```

Print the final remaining chains

| data value| code structure    | description |
| ------ | ---------------------| -------------|
|1| mem_alnreg_v.n |number of remaining chain |

## [line 9](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1078)

In function ```mem_align1_core```

Print the details of all the final chains line by line.
If there are five chains, then it prints five lines

```c
** 101, [0,101) <=> [90,191)
```

```c
printf("** %d, [%d,%d) <=> [%ld,%ld)\n", p->score, p->qb, p->qe, (long)p->rb, (long)p->re)
```
| data value| code structure    | description |
| ------ | ---------------------| -------------|
|101| mem_alnreg_v.a[i]->score |socre of chain[i] |
|0| mem_alnreg_v.a[i]->qb |[qb,qe): query sequence in the alignment |
|101| mem_alnreg_v.a[i]->qe |[qb,qe): query sequence in the alignment |
|90| mem_alnreg_v.a[i]->rb|[rb,re): reference sequence in the alignment |
|191| mem_alnreg_v.a[i]->re |[rb,re): reference sequence in the alignment |
# stucture of function

![](https://i.imgur.com/8QhYtNL.png)

## [mem_align1_core](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1051)


### [mem_chain](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L251)

SMEM algorithm
- input: 
    1. bwt_t(acumulative array, occurrence array, suffix array etc)
    2. bntseq_t(data in .ann .amb file) see [here](https://github.com/geniusphil/bwa_fpga/wiki/File-Formats-and-Corresponding-Codes)
    3. pac 
- operation:
    - [mem_collect_intv](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L114)
        - first pass: find all SMEMs
        - second pass: find MEMs inside a long SMEM 
        - third pass: LAST-like ???
        - use bi-interval extension function: [bwt_smem1a](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.c#L289): forward and backward search for calculating the bi-interval.  Given a query _q_, collect potential SMEMs covering position _x_ and store them in _mem_. Return the end of the longest exact match starting from _x_.
	 
        ```c
        int bwt_smem1a(const bwt_t *bwt, int len, const uint8_t *q, int x, int min_intv, uint64_t max_intv, bwtintv_v *mem, bwtintv_v *tmpvec[2])
        ```
        
- output: mem_chain_v


### [mem_chain_flt](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L327)

Filtering chain

- input:```mem_chain_t *```

- operation:
    - compute the weight of each chain and drop chains with small weight

    - pairwise chain comparisons, check the overlap


- output: free discird chain and output new ```mem_chain_t *```
- return: number of remaining chains

### [mem_flt_chained_seeds](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L598)

Test if a seed is good enough

- input:```mem_chain_t*, bnt_seq_t, pac*``` etc.


- operation:

    use SW to check the seed
     #### [*mem_seed_sw*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L571)-
     - check: if the seed is longer than the max-extend, no need to do SW
    
     - check: if the seed seems good enough, no need to do SW
     - [ksw_align2](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/ksw.c#L339):actual SW algorithm, call [ksw_i16](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/ksw.c#L232) or [ksw_u8](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/ksw.c#L111) depend on number of bytes used to store a score
- output: new ```mem_chain_t```

### [mem_chain2aln](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L632)


SW algorithm

input: 
1. query
2. bntseq_t(data in .ann .amb file) see [here](https://github.com/geniusphil/bwa_fpga/wiki/File-Formats-and-Corresponding-Codes)
3. mem_chain_t


output: store the results in [mem_alnreg_v](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L79) 


#### [*ksw_extend2*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/ksw.c#L380)
    Actual SW algorithm, return the final score
    
```c
    int ksw_extend2(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int end_bonus, int zdrop, int h0, int *_qle, int *_tle, int *_gtle, int *_gscore, int *_max_off)    
```

input: 
1. query
2. target



output: align score

figure below is the detailed part of the ```ksw_extend2```, could just skip it><
![](https://i.imgur.com/slwIGDC.png)

---

![](https://i.imgur.com/Il4f145.png)



### [mem_sort_dedup_patch](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L437)

De-overlap single-end hits??
- input:```mem_alnreg_t*```


- operation:

  use ```mem_patch_reg``` to compare every element in ```mem_alnreg_t*```,
  
  
  

 -  ####  [*mem_patch_reg*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L406)

    Return value: score

    -  Check:
        1. on different strands
        2. it is not colinear

    -   Then print:
    ```c
    printf("* potential hit merge between [%d,%d)<=>[%ld,%ld) and [%d,%d)<=>[%ld,%ld), @ %s; w=%d, r=%.4g\n",
    a->qb, a->qe, (long)a->rb, (long)a->re, b->qb, b->qe, (long)b->rb, (long)b->re, bns->anns[a->rid].name, w, r);

    ```


     -   check: 
 
           1. whether the bandwidth or the relative bandwidth is too large
           2. whether it is more permissive if overlapping on both ref and query


     -   Then print:
  
    ```c
    printf("* test potential hit merge with global alignment; w=%d\n", w)
    ```


    -    Predicted score from query and ref, and store in q_s and r_s

     -  and print:   


        ```c
            printf("* score=%d;(%d,%d)\n", score, q_s, r_s)
          ```
 
     - Return score 


- output: exclude the identical hit, new ```mem_alnreg_t*```
- return: the number of alignments remained

---

# stucture of data 

![](https://i.imgur.com/BX3k2Sg.png)

## [struct worker_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1161)
```c
 typedef struct { 
   const mem_opt_t *opt; //serveral options, see 
   //https://github.com/geniusphil/bwa_fpga/blob/dev_combine/bwa-0.7.17_original/bwamem.h#L57
   
   const bwt_t *bwt; //bwt details EX: suffix array occurance array etc
   //https://github.com/geniusphil/bwa_fpga/blob/dev_combine/bwa-0.7.17_original/bwt.h#L58
   const bntseq_t *bns; 
   const uint8_t *pac; 
   const mem_pestat_t *pes; 
   smem_aux_t **aux; 
   bseq1_t *seqs; 
   mem_alnreg_v *regs; // array!! a lot of query, a lot of mem_alnreg_v!!(each mem_alnreg_v has a lot of mem_alnreg_t(a lot of alignments!!))
   int64_t n_processed; 
   }worker_t; 


```
## [struct mem_opt_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L57)

serveral options

```c 
typedef struct {
	int a, b;               // match score and mismatch penalty
	int o_del, e_del;// ???
	int o_ins, e_ins;// ???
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

## [struct bwt_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.h#L58)

bwt details EX: suffix array, occurance array etc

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



## [struct bntseq_t](https://github.com/lh3/bwa/blob/master/bntseq.h#L56)
details after doing 'bwa index' command 
EX:the information in .ann file, .amb file etc

```c 
typedef struct {
    int64_t l_pac; //length of .pac file
    int32_t n_seqs; // length of *anns
    uint32_t seed; // ???
    bntann1_t *anns; // n_seqs elements
    int32_t n_holes; //  length of *ambs
    bntamb1_t *ambs; // n_holes elements
    FILE *fp_pac; //.pac files
} bntseq_t;

```
see the details in 
(https://github.com/geniusphil/bwa_fpga/wiki/File-Formats-and-Corresponding-Codes)

## [struct bseq1_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwa.h#L33)


store the information of the sequence.

```c 
 typedef struct { 
   int l_seq, id; 
   char *name, *comment, *seq, *qual, *sam; 
   } bseq1_t;

```
## [struct smem_aux_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L95)
 
```mem1``` is the match intervals
```mem``` is the match intervals filtered by checking the seed length(too short is filtered~)
```tmpv[2]``` ???
see function [mem_collect_intv](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L114)


```c 
 typedef struct { 
   bwtintv_v mem, mem1, *tmpv[2]; 
   } smem_aux_t; 

```
***[struct bwtintv_v](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.h#L64)***

"_v" means "vector", store an vector of bwtint_t

```c 
typedef struct { size_t n, m; bwtintv_t *a; } bwtintv_v;
```
n: length of vector
m: maximum length of vector
a: vector

***[struct bwtintv_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.h#L62)***

Bi-interval of SMEM’s in suffix array

x[0]:`k`--> The start location of SA interval of the query sequence `Q`

x[1]:`l` --> The start location of SA interval of the reversed complement of query sequence `Q'`

x[2]:`s` --> The length of suffix array interval of the query sequence

info: ???


```c
typedef struct {
	bwtint_t x[3], info;
} bwtintv_t;
```
***[struct bwtint_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwt.h#L44)***

define a type 
```c
typedef uint64_t bwtint_t;
```
## [struct mem_alnreg_v](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L79)

vector of mem_alnreg_t
```c
typedef struct { size_t n, m; mem_alnreg_t *a; } mem_alnreg_v;
```
n: length of vector
m: maximum length of vector
a: vector

***[struct mem_alnreg_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L77)***

Store the result after alignment
```c
typedef struct {
	int64_t rb, re; // [rb,re): reference sequence in the alignment
	int qb, qe;     // [qb,qe): query sequence in the alignment
	int rid;        // reference seq ID
	int score;      // best local SW score
	int truesc;     // actual score corresponding to the aligned region; possibly smaller than $score
	int sub;        // 2nd best SW score
	int alt_sc;
	int csub;       // SW score of a tandem hit
	int sub_n;      // approximate number of suboptimal hits
	int w;          // actual band width used in extension
	int seedcov;    // length of regions coverged by seeds
	int secondary;  // index of the parent hit shadowing the current hit; <0 if primary
	int secondary_all;
	int seedlen0;   // length of the starting seed
	int n_comp:30, is_alt:2; // number of sub-alignments chained together
	float frac_rep;
	uint64_t hash;
} mem_alnreg_t;

```

# processing flow chart of function mem_chain2aln(SW algorithm)

1. [test whether extension has been made before](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L671)



2. [the seed is (almost) contained in an existing alignment; further testing is needed to confirm it is not leading to a different aln](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L690)
    ```c
	printf("** Seed(%d) [%ld;%ld,%ld] is almost contained in an existing alignment [%d,%d) <=> [%ld,%ld)\n", k, (long)s->len, (long)s->qbeg, (long)s->rbeg, av->a[i].qb, av->a[i].qe, (long)av->a[i].rb, (long)av->a[i].re);
    ```   
Check overlapping seeds in the same chain.
If there is no overlapping seeds; then skip extension. Else printf and continue following steps.

```c
    printf("** Seed(%d) might lead to a different alignment even though it is contained. Extension will be performed.\n", k)
```
3.  [inform that it is ready to do the extension](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L714) 
    ```c
     err_printf("** ---> Extending from seed(%d) [%ld;%ld,%ld] @ %s <---\n", k, (long)s->len, (long)s->qbeg, (long)s->rbeg, bns->anns[c->rid].name);
     ```
3. [left extension](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L715)

    ```c			
    printf("*** Left ref:   "); for (j = 0; j < rmax[1] - rmax[0] - re; ++j) putchar("ACGTN"[(int)rseq[re+j]]); putchar('\n');
    printf("*** Left query: "); for (j = 0; j < l_query - qe; ++j) putchar("ACGTN"[(int)query[qe+j]]); putchar('\n');
    printf("*** Left extension: prev_score=%d; score=%d; bandwidth=%d; max_off_diagonal_dist=%d\n", prev, a->score, aw[0], max_off[0]) 
    ```
| data value| code structure    | description |
| ------ | ---------------------| -------------|
|TGAGGA...| rs[j] |Left ref |
|GGAGGA...| qs[j] |Left query |
|53| mem_alnreg_t->score (before SW) |prev_score |
|96| mem_alnreg_t->score (after SW)|score after extension |
|100| aw[0] |Left bandwidth |
|0| max_off[0] |Left max_off_diagonal_dist |

4. [right extension](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L746)
    ```c			
    printf("*** Right ref:   "); for (j = 0; j < rmax[1] - rmax[0] - re; ++j) putchar("ACGTN"[(int)rseq[re+j]]); putchar('\n');
    printf("*** Right query: "); for (j = 0; j < l_query - qe; ++j) putchar("ACGTN"[(int)query[qe+j]]); putchar('\n');
    printf("*** Right extension: prev_score=%d; score=%d; bandwidth=%d; max_off_diagonal_dist=%d\n", prev, a->score, aw[0], max_off[0]) 
    ```
    
    [ Example from read ERR194147.705955657'/2
 in \[Test2\] Whole Chip level](https://github.com/geniusphil/bwa_fpga/issues/10)

    ```
    *** Right ref:   TGAGGAATCTAGCTGTTCTGGGGCCCCGGGCTGTTCAGAATCCATTGTAAACCATTGGAAAGCAGGTTTGTGTATTTGTTTAACTGCATCTTGTGGCTGGTCATTGTCTCTGTCTAAGCTCTCA
    *** Right query: GGAGGAATCTAGCTGTTCTGGGGCCCCGGGCTGTTCAGAATCCATTGT
    *** Right extension: prev_score=53; score=96; bandwidth=100; max_off_diagonal_dist=0
    ```
| data value| code structure    | description |
| ------ | ---------------------| -------------|
|TGAGGA...| rseq[j] |Right ref |
|GGAGGA...| query[j] |Right query |
|53| mem_alnreg_t->score (before SW) |prev_score |
|96| mem_alnreg_t->score (after SW)|score after extension |
|100| aw[1] |right bandwidth |
|0| max_off[1] |right max_off_diagonal_dist |


p.s. if operating the left extension, then would print aw[0] an max_off[0]

5. [print final results](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L772)


    ```c
    printf("*** Added alignment region: [%d,%d) <=> [%ld,%ld); score=%d; {left,right}_bandwidth={%d,%d}\n", a->qb, a->qe, (long)a->rb, (long)a->re, a->score, aw[0], aw[1]);
    ```




