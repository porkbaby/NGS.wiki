# [bwa_gen_cigar2:append MD to CIGAR](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwa.c#L121)
```c
uint32_t *bwa_gen_cigar2(const int8_t mat[25], int o_del, int e_del, int o_ins, int e_ins, int w_, int64_t l_pac, const uint8_t *pac, int l_query, uint8_t *query, int64_t rb, int64_t re, int *score, int *n_cigar, int *NM)

```
### called by
-    bwa_gen_cigar-->gen_cigar-->write_aux-->bsw2_aln_core-->no use currently
-    [mem_reg2aln](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwamem.c#L1117)
        -    generate the CIGAR for mem_aln_t(the out put of mem_reg2aln), and calculate the global score~
```c
a.cigar = bwa_gen_cigar2(opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w2, bns->l_pac, pac, qe - qb, (uint8_t*)&query[qb], rb, re, &score, &a.n_cigar, &NM);

```
-    [mem_patch_reg](https://github.com/geniusphil/bwa_fpga/blob/5ad4746afac752ea36ae0814e0280c6378162a95/bwa-0.7.17_original/bwamem.c#L428)
        -    set n_cigar and NM to NULL POINTER!!!
        -    Thus, [would not compute NM and MD](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bwa.c#L169)
        -  only calculate the score  
        
```c
bwa_gen_cigar2(opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w, bns->l_pac, pac, b->qe - a->qb, query + a->qb, a->rb, b->re, &score, 0, 0);

```

## process

###  reject if negative length or bridging the forward and reverse strand
```c
if (l_query <= 0 || rb >= re || (rb < l_pac && re > l_pac)) return 0; 
```
### check the seq is on the forward or reverse strand, and generate the seq  (the seq would be given to ksw_global2 )
```c
rseq = bns_get_seq(l_pac, pac, rb, re, &rlen);
```
### set the band-width

###  NW alignment (call ksw_global2)
-    compute global score
-    genearte cigar

        -    *EX:
cigar = [500000,400001,110000]
explanation: 50 match, 40 insertion, 11 deletion
n_ciger=3*
### compute NM(Edit distance= number of mismatch + number of gap)and MD(Mismatching positions/bases)



### add the NM information in the back of the cigar

*EX:
new cigar=[500000,400001,110000,1, T, 2, T, 5, C, 8, T]
explanation:mismatch occur at 1, 2, 5, 8,and the corresponding ref base is T, T, C, T 
NM=4*



### List of All variable used
|variable|description|type|
|------------|------------|------------------|
|mat[25]|scoring matrix: (ATCGN)*(ATCGN): 5*5matrix	|const int8_t[25]|
|o_del|option|int|
|e_del|option|int|
|o_ins|option|int|
|e_ins|option|int|
|w_|band width|int|
|l_pac|length of fererence|int64_t|
|pac|reference|const uint8_t *|
|l_query|length of query|int|
|query|query|uint8_t|
|rb|read begining|int64_t|
|re|read end|int64_t|
|score|score|int|
|n_cigar|number of CIGAR elements EX:20M30D51M-->3 elements|int*|
|NM|Edit distance|int|


### List of All variable changed
|variable|description|type|
|------------|------------|------------------|
|score|score|int|
|n_cigar|number of CIGAR elements|int*|
|cigar|BAM encoded CIGAR|uint32_t|
|NM|Edit distance= n_mm + n_gap|int|
ps: n_gap= len(insert) + len(delete)


### CIGAR format
#### M is alignmant match, but still could be math or mismatch  (see the definition below)
![](https://i.imgur.com/cervXp9.jpg)

### Algorithm of compute NM and MD(only appear in mem_reg2aln, not in mem_patch_reg)

##### CIGAR in the BAM encoding: opLen<<4|op; op to integer mapping: MIDSH=>01234
```c
if (op == 0) { // match
    for (i = 0; i < len; ++i) {
        if (query[x + i] != rseq[y + i]) {
            kputw(u, &str);
            kputc(int2base[rseq[y+i]], &str);
            ++n_mm; u = 0;
        } else ++u;
```
#### mark the different place

-    storage format:
        -    Match alignment EX:1T5T7T8G
                -     number is the position of teh differnet thing, and the character is the corret answer in refernece genome
        -    Deletion EX: 1^T 5^T
                -    number is the positon of the different thing, ^ mean the deletion, and the character means the things been deleted
        -    Insertion
                -    would not store any infomation in str



||||||||||||||
|-------------------|------------|------------|------------------|------------|------------|------------------|------------|------------|------------------|------------|------------|------------------|
|ref|A|T|C|-|A|A|A|A|A|A|A|A|
|query|A|A|A|A|A|A|A|-|A|A|A|A|


#### str:1 T 2 C 7 ^ A
#### NM = mismatch+gap=2+1=3 


### unit32_t cigar example:


-    cigar:[100000,200001,300010]
-    n_cigar:3
-    explanation: 10 match, 20 insertion, 30 deletion
        -    0 match
        -    1 insert
        -    2 delete
        -    3 soft clip
        -    4 hard clip

































































































































































































































































































































































### new cigar:

old cigar generated by ksw_global2 =[500000,400001,110000]
bwa_gen_cigar2 final output new cigar =[500000,400001,110000,1, T, 2, T, 5, C...] MD 位置惠存在後面
