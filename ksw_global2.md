# [ksw_global2](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/ksw.c#L504)
```c
int ksw_global2(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int *n_cigar_, uint32_t **cigar_)

```
```c
	 * @param qlen    query length
	 * @param query   query sequence with 0 <= query[i] < m
	 * @param tlen    target length
	 * @param target  target sequence with 0 <= target[i] < m
	 * @param m       number of residue types
	 * @param mat     m*m scoring mattrix in one-dimension array
	 * @param gapo    gap open penalty; a gap of length l cost "-(gapo+l*gape)"
	 * @param gape    gap extension penalty
	 * @param w       band width
	 * @param n_cigar (out) number of CIGAR elements
	 * @param cigar   (out) BAM-encoded CIGAR; caller need to deallocate with free()
	 *
	 * @return        score of the alignment
```
If there are gaps , do Needleman-Wunsch algorithm for global alignment(at most three times).

### Operation


##### NW algorithm
##### CIGAR generating (enter to this block only when called by mem_reg2aln)


### called by
-    [bwa_gen_cigar2](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwa.c#L167)
-    ksw_global
        -    ksw_global would be called by 
                -    [bwa_sw_core](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwape.c#L434)
                -    [bwa_refine_gapped_core](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwase.c#L169)
                
### List of All variable used

|variable|description|type|
|------------|------------|-------------|
|mem_opt_t->o_del|option|int|
|mem_opt_t->e_del|option|int|
|mem_opt_t->o_ins|option|int|
|mem_opt_t->e_ins|option|int|
|mem_opt_t->mat|scoring matrix| int8_t mat[25]|
|m|number of residue types: 5|int|
|qlen|new length of query sequence, mem_lanreg_t1->qe - mem_alnreg_t2->qb|int|
|query|new query sequence, query(from ) + mem_alnreg_t1->qb|const uint8_t*|
|tlen|length of the target sequence|int|
|target|target sequence|const uint8_t*|
|w|bandwidth,  to decide teh maximum #columns of the backtrack matrix ->[col=min(2w+1,qlen)]|int|
|n_cigar_|number of CIGAR elements, would be 0 as an input in the begining|int *|
|cigar_|BAM-encoded CIGAR, would be 0 as an input in the begining|uint32_t **|
| MINUS_INF|macro|-0x40000000|

l_query: b->qe - a->qb
query: query + a->qb


---

### List of All variable changed
|variable|description|type|
|------------|------------|-------------|
|n_cigar_|number of CIGAR elements|int|
|cigar_|BAM-encoded CIGAR|uint32_t**|
|score|return the score of alignment|int|

# bwa_gen_cigar2 existed in
-    mem_patch_reg
-    mem_reg2aln

# 	Smith–Waterman algorithm(local)	vs Needleman–Wunsch algorithm(global)
|method|SW|NW|
|--------------|------------|-----------|
|Initialization|	First row and first column are set to 0	|First row and first column are subject to gap penalty|
|Scoring|	Negative score is set to 0|	Score can be negative|
Traceback	|Begin with the highest score, end when 0 is encountered	|Begin with the cell at the lower right of the matrix, end at top left cell|
