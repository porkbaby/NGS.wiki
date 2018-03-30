Code trace for the logout file--worker2
===

# [Sample of log file](https://github.com/geniusphil/bwa_fpga/issues/10)

Use read ERR194147.705955640 in [Test2] Whole Chip level - alignment as an example

```
=====> Finalizing read pair 'ERR194147.705955640' <=====
* Band width: inferred=0, cmd_opt=100, alnreg=100
* Final alignment: w2=0, global_sc=101, local_sc=101
* Band width: inferred=0, cmd_opt=100, alnreg=100
* Final alignment: w2=0, global_sc=101, local_sc=101
* Band width: inferred=0, cmd_opt=100, alnreg=100
* Final alignment: w2=0, global_sc=101, local_sc=101
* Band width: inferred=0, cmd_opt=100, alnreg=100
* Final alignment: w2=0, global_sc=101, local_sc=101
ERR194147.705955640	97	chr21:5044300-5044700	91	60	101M	=	290	300	TCTCCCGTGCATGTCGGGGACACAGGCTTTCGTCCTCAGCAGTTGTGCAGGTCAGGTGGGGACTCAGGGAAGGCAGCCGGGCTGGGTGAGAGCTTAGACAG	CCCFFFFFHHHHHIJJJJJEIIIGIJIJJJJJJJJJJJJJJIGIJIIIIJJEHHGH?DFDDBDDDDDDDDDDDDDBBBDDDDDDDD998BACBCDCDCDDA	NM:i:0	MD:Z:101	MC:Z:101M	AS:i:101	XS:i:0
ERR194147.705955640	145	chr21:5044300-5044700	290	60	101M	=	91	-300	TAGATTCCTCACTCCTCTCCATTCTCAGGCCAACCTGTGGTCTCATTTTATAAAAAAGAGATTGGGCTGGTTTACTCAGCCAAGAAACATCGAAGAGATGG	DDDDDDDC@A?BADBA@CDDDECEEDFFFFHHCGHJJJJJJJJIIJJIIIIJJJJJJJJIHCIJIFIJJJIIHHJJIIJJJJJIJJJJGHHHHFFFFFCCC	NM:i:0	MD:Z:101	MC:Z:101M	AS:i:101	XS:i:0
```
# Describe the log file line by line

## [Line1](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1193)
```
=====> Finalizing read pair'ERR194147.705955640' <=====
```
```c
printf("=====> Finalizing read '%s' <=====\n", w->seqs[i].name)
```

In function ```worker2```
print the read name

## [Line2](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1111)
```
* Band width: inferred=0, cmd_opt=100, alnreg=100

```
```c
printf("* Band width: inferred=%d, cmd_opt=%d, alnreg=%d\n", w2, opt->w, ar->w)
```
In function ```mem_reg2aln```
print three kinds of bandwidth and choose three of one 

priority: 
```if (w2 > mem_opt_t->w) w2 = w2 < mem_alnreg_t->w? w2 : mem_alnreg_t->w ```

| data value| code structure    | description |
| ------ | ---------------------| -------------|
|0|w2 |inferred bandwidth computed by ```infer_bw ```|
|100|mem_opt_t->w|band width in cmd_opt|
|100| mem_alnreg_t->w |actual band width ??|



## [Line3](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1118)
```
* Final alignment: w2=0, global_sc=101, local_sc=101
```
```c
printf("* Final alignment: w2=%d, global_sc=%d, local_sc=%d\n", w2, score, ar->truesc);
```
In function ```mem_reg2aln```

| data value| code structure    | description |
| ------ | ---------------------| -------------|
|0|w2 |new bandwidth choosed above|
|101| score|global score computed by global alignment|
|101| mem_alnreg_t->truesc |actual bandwidth corresponding to the aligned region; possibly smaller than $score|

## [Line10](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L825)
```
ERR194147.705955640	97	chr21:5044300-5044700	91	60	101M	=	290	300	TCTCCCGTGCATGTCGGGGACACAGGCTTTCGTCCTCAGCAGTTGTGCAGGTCAGGTGGGGACTCAGGGAAGGCAGCCGGGCTGGGTGAGAGCTTAGACAG	CCCFFFFFHHHHHIJJJJJEIIIGIJIJJJJJJJJJJJJJJIGIJIIIIJJEHHGH?DFDDBDDDDDDDDDDDDDBBBDDDDDDDD998BACBCDCDCDDA	NM:i:0	MD:Z:101	MC:Z:101M	AS:i:101	XS:i:0

```
in function ```mem_aln2sam```

print SAM in the end of the logout file


# stucture of function
![](https://i.imgur.com/0p9ElnX.png)
### [mem_mark_primary_se()](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L522)

- input: ```mem_alnreg_t*```array
- operation:
    change the value of mem_alnreg_t->secondary_all and mem_alnreg_t->secondary based on the score computed by mem_mark_primary_se_core()

  -  #### [mem\_mark\_primary\_se\_core()](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L492)
        - compare all ```mem_alnreg_t``` one by one to check whether they are overlap. If yes, change the value of ```mem_alnreg_t->sub ```and``` mem_alnreg_t->score```.
    
        - output: new ```mem_alnreg_t*``` 

### [mem_reorder_primary5()](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L979)

- input: ```mem_alnreg_v*```

- operation: reorder the```mem_alnreg_t``` ```in mem_alnreg_v```, the first alignment must be the left most one


- output:
new ```mem_alnreg_v*```
### [mem_reg2sam()](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1003)

- #### [*mem_gen_alt()*](https://github.com/lh3/bwa/blob/master/bwamem_extra.c#L98)
   
   
    - Input: ```mem_alnreg_v*```(a lot of alignment result), query,``` bntseq_t*```
    - operation: use```mem_reg2aln()``` to generate the alternative mapping


    - Return: ```char**``` ( an array of string, 10 results 10 strings)  

-    #### [*mem_reg2aln()*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L1089)

     - input: ```mem_alnreg_t``` 

     - operation: 
          - [infer_bw](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L792): infer the bandwidth
          - print three kinds of bandwidth
         
          ```c
          printf("* Band width: inferred=%d, cmd_opt=%d, alnreg=%d\\n", w2, opt->w, ar->w);
          ```

         - [bwa_gen_cigar2](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwa.c#L121):
             - Generate CIGAR when the alignment end points are known.
         
         
             - If there are gaps(insertion or deletion),  and print the details:(not shown in this example since all the reads in Whole Chip level, Group1 are perfect match)
           
           
             
             ```c
            printf("* Global bandwidth: %d\n", w);
			printf("* Global ref:   "); for (i = 0; i < rlen; ++i) putchar("ACGTN"[(int)rseq[i]]); putchar('\n');
			printf("* Global query: "); for (i = 0; i < l_query; ++i) putchar("ACGTN"[(int)query[i]]); putchar('\n');  
             ```
            - [ksw_global2](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/ksw.c#L504)
                If there are gaps , do Needleman-Wunsch algorithm for global alignment.
                 
            
     - Add clipping to CIGAR   
        
     - store the fields in ```mem_aln_t``` that would used in SAM files

     - output:```mem_aln_t```

- #### [*mem_aln2sam()*](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.c#L826)
    * input: 12 fields ```mem_aln_t```:FLAG,RNAME,POS,MAPQ,CIGAR,TLEN,OPTIONAL TAG,```bseq1_t```:QNAME,SEQ,QUAL


    * operation: write the sam files into ```kstring_t```

    - output:```kstring_t```

- final store the ```kstring_t``` into ```bseq1_t->s```

---
### Relative data structure
[mem_opt_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L57)
```c
typedef struct {
	int a, b;               // match score and mismatch penalty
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
[mem_alnreg_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L77)

details of alignment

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
[mem_aln_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L97)

store some fields that would used in SAM files(other fields stored in ```bseq1_t```)

```c
typedef struct { // This struct is only used for the convenience of API.
	int64_t pos;     // forward strand 5'-end mapping position
	int rid;         // reference sequence index in bntseq_t; <0 for unmapped
	int flag;        // extra flag
	uint32_t is_rev:1, is_alt:1, mapq:8, NM:22; // is_rev: whether on the reverse strand; mapq: mapping quality; NM: edit distance
	int n_cigar;     // number of CIGAR operations
	uint32_t *cigar; // CIGAR in the BAM encoding: opLen<<4|op; op to integer mapping: MIDSH=>01234
	char *XA;        // alternative mappings

	int score, sub, alt_sc;
} mem_aln_t;
```
[bseq1_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwa.h#L33)


store the details in SAM file

```c 
 typedef struct { 
   int l_seq, id; 
   char *name, *comment, *seq, *qual, *sam; 
   } bseq1_t;

```