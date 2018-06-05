# [mem_matesw](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L111)
```c
int mem_matesw(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
 const mem_pestat_t pes[4], const mem_alnreg_t *a, int l_ms, const uint8_t *ms, mem_alnreg_v *ma)
```


## Called by mem_sam_pe in (https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L274):

```c
mem_matesw(opt, bns, pac, pes, &b[i].a[j], s[!i].l_seq, (uint8_t*)s[!i].seq, &a[!i]);
```
-   Be called by mem_sam_pe [twice](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L272):
    -   use read1's position to determine the target's seq of read2
    -   use read2's position to determine the target's seq of read1
    
|variable|description|
|------------|------------|
|opt| several option |
|bns|https://github.com/lh3/bwa/blob/master/bntseq.h#L56|
|pac|information of the refernece sequence|
|pes|pes[4]:the constraint of FF FR RR RF, determined by mem_pestats |
|&b[i].a[j]| the alignment infomation of primary sequence|
|s[!i].l_seq|the length of mate seq|
|s[!i].seq| the mate seq|
|a[!i]|mem_alnreg_v of the mate|

## Inside mem_matesw

*    [check if the orientation is supported by sufficient data
](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L116)
if the data not enough, set skip[r]=1, skip this scenario
```c
for (r = 0; r < 4; ++r)
		skip[r] = pes[r].failed? 1 : 0;
```
*    [check which orinentation has been found](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L118)
 If considered to be properly paired, no need to perform SW
```c
or (i = 0; i < ma->n; ++i) { // check which orinentation has been found, ma->n:原本在worker1就有找到的alignment
		int64_t dist;
		r = mem_infer_dir(l_pac, a->rb, ma->a[i].rb, &dist);
		if (dist >= pes[r].low && dist <= pes[r].high) //lower and upper bounds within which a read pair 
        //is considered to be properly paired
			skip[r] = 1;
	}
```
### data storage principle
![](https://i.imgur.com/SAhKlyj.jpg)
![](https://i.imgur.com/CNw0Gng.jpg)
### [mim_infer_dir](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L120)
![](https://i.imgur.com/SiWpjOZ.jpg)
*    If is_rev, complement the read2

```c
if (is_rev) {
			rev = malloc(l_ms); // this is the reverse complement of $ms
			for (i = 0; i < l_ms; ++i) rev[l_ms - 1 - i] = ms[i] < 4? 3 - ms[i] : 4;
			seq = rev;//actually rev is fwd//現在情況是seq是reverse , 他把seq轉了  所以rev其實是fowqrd 方向+_+
		} else seq = (uint8_t*)ms;
```
*    If if_rev, Swap rb re temporary
![](https://i.imgur.com/jp2unQK.jpg)
* setting the target(reference) sequence range(rb and re)

![](https://i.imgur.com/JSBmn91.jpg)



*    [bns_fetch_seq](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L146)
        *    [fetch the seq](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/bntseq.c#L421)
    

* [ksw_align2](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/ksw.c#L343)
    * call ksw_i16 or ksw_u8
    * description of ksw_align2
``` 
	/**
	 * Aligning two sequences
	 *
	 * @param qlen    length of the query sequence (typically <tlen)
	 * @param query   query sequence with 0 <= query[i] < m
	 * @param tlen    length of the target sequence
	 * @param target  target sequence
	 * @param m       number of residue types
	 * @param mat     m*m scoring matrix in one-dimension array
	 * @param gapo    gap open penalty; a gap of length l cost "-(gapo+l*gape)"
	 * @param gape    gap extension penalty
	 * @param xtra    extra information (see below)
	 * @param qry     query profile (see below)
	 *
	 * @return        alignment information in a struct; unset values to -1
	 *
	 * When xtra==0, ksw_align() uses a signed two-byte integer to store a
	 * score and only finds the best score and the end positions. The 2nd best
	 * score or the start positions are not attempted. The default behavior can
	 * be tuned by setting KSW_X* flags:
	 *
	 *   KSW_XBYTE:  use an unsigned byte to store a score. If overflow occurs,
	 *               kswr_t::score will be set to 255
	 *
	 *   KSW_XSUBO:  track the 2nd best score and the ending position on the
	 *               target if the 2nd best is higher than (xtra&0xffff)
	 *
	 *   KSW_XSTOP:  stop if the maximum score is above (xtra&0xffff)
	 *
	 *   KSW_XSTART: find the start positions
	 *
	 * When *qry==NULL, ksw_align() will compute and allocate the query profile
	 * and when the function returns, *qry will point to the profile, which can
	 * be deallocated simply by free(). If one query is aligned against multiple
	 * target sequences, *qry should be set to NULL during the first call and
	 * freed after the last call. Note that qry can equal 0. In this case, the
	 * query profile will be deallocated in ksw_align().
	 */
```
*    print out the score and the alignment details
 ```
*** 101, [452,1000], 1:1, (552,653), (1181,1282) == (1181,1282)
*** 101, [1081,1923], 1:1, (1181,1282), (552,653) == (552,653)
*** 101, [445,1000], 1:1, (545,646), (1212,1313) == (1212,1313)
*** 101, [1112,1954], 1:1, (1212,1313), (545,646) == (545,646)
*** 94, [371,1000], 1:1, (471,572), (1224,1325) == (1224,1323)
*** 101, [1124,1966], 1:1, (1224,1325), (471,572) == (471,572)
*** 36, [282,1000], 1:1, (382,483), (1148,1204) == (1148,1204)
*** 101, [1048,1890], 1:1, (1148,1204), (382,483) == (382,483)
```
```
printf("*** %d, [%lld,%lld], %d:%d, (%lld,%lld), (%lld,%lld) == (%lld,%lld)\n", aln.score, rb, re, is_rev, is_larger, a->rb, a->re, ma->a[0].rb, ma->a[0].re, b.rb, b.re);
```
*  If if_rev,  Finally swap qe and qb after SW

```c
b.qb = is_rev? l_ms - (aln.qe + 1) : aln.qb;    //轉回來 
                //aln.qb--------------------aln.qe+1
                //qe-----------------------qb       
```
![](https://i.imgur.com/0anPfW9.jpg)
* put the alignment in mem_alnreg_v and sort it based on the score (high to low)
* return the number of possible alignment
* sample of input parameter:
```c
>>>>>>>>>>mem_matesw(opt, bns, pac, pes, &b[i].a[j], s[!i].l_seq, (uint8_t*)s[!i].seq, &a[!i]);<<<<<<<<<
pac:
8d4565fa5d702e7a8f12bbc9451b527bc3ff3fc20e122e2a5347bc38252ef9d125d57eb47ffb8782a4eef4a423efaba7bbfedf7d49da53ac97baa171deeb552a271deeaa7bf7bd24a829de57e7bc9d7a2a79a1a45e7bbd12384bc7d5cacb793bea5d5287af77a90ee2848480503de52ffc0cafcf789438b853a5ea312df88d58a0b9178a6b4bc43faff3b3f3f3ff3fcfcfcfcfeffe21a29f9ded9529e8b92e9b8dda74599d65d59bd794f75e5d25d58b27a8712995945397a70fffccffcb221aafd16ef2528eb74375e176e359597797540b9ea3c4a6e2514754910faffb13f4a88e6792bad204b11a96a66ba7465ec35491fe27000000000000002100000002000300000000000000000002100000003c66643a343e00c817d5a5fb7f002000000002100000003c66643a333e00e817d5a5fb7f00000000002100000002000400000000000000000002140000000000000000000000000000000000000063f0b771280434eff74c1bd185f22e834b36d65bfcb8008098d72f8d320000000170000000160000000210000000f6161a18a30c0c1dc4f145994817cb255b16996e99525568847d978455517d530000000490000000300000000340000000553ca99155299a4694c59b5b9dcd6b7a99d6559aa749259a57ed2850a474a71e6400000007e000000058000000046000000045365803a000a4942926425599dca2c6c5fdff26773cf3c35ca66645920000000a000000007100000005d00000004dc3e584fc63de55b3eaf4191508a3866542370de650d71672428370ab55c1b70000000c700000008a00000007800000006a8458607d579bbca8252e997ff7fc9ba39fae3dc94a6fec1d45ad4b2aa9a36cd0000000e70000000b40000000980000000b93e3d6c9566962a5099d3157b239a9456288ac9e06a58b89a7b96e97a154599e20000000121000000e20000000aa0000000925fac5f701e58c655ade7d5451aa192bfaf93f3eb17d8fef009528ba63f2ff000000033100000021000000cc0000000ece39f0122f388a9eadfcb310b93aeaeae0832abc2321b0f683a6ba41be2910000003e10000002d1000000
stat0:
mem_pestat_t[0]:		high:0	low:0	
stat1:
mem_pestat_t[1]:		high:742	low:1	
stat2:
mem_pestat_t[2]:		high:0	low:0	
stat3:
mem_pestat_t[3]:		high:0	low:0	
s[!i].l_seq:101
seqs:30000030300000003302110221032232212221211323023111021301312220221320221022020032210220012122222212222
&b[i].a[j].[rb,re][qb,qe]:[140718630766976,140718630766984][-1677719152,-1677719148]
&a[!i].n:140718697965800
```

### List of All variable used
|variable|description|type|
|------------|------------|------------------|
|[KSW_XSUBO](https://github.com/geniusphil/bwa_fpga/blob/1b9b8773dc6611796ed259dbd1d57c744c550fac/bwa-0.7.17_dev/ksw.h)|track the 2nd best score and the ending position on the target if the 2nd best is higher than (xtra&0xffff)|```#define KSW_XSUBO  0x40000```|
|KSW_XSTART|find the start positions|```#define KSW_XSTART 0x80000```|
|KSW_XBYTE |use an unsigned byte to store a score. If overflow occurs, kswr_t::score will be set to 255|```#define KSW_XBYTE  0x10000```|
|[mem_opt_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L57)->min_seed_len|option|int|
|mem_opt_t->a|option|int|
|mem_opt_t->mat|scoring matrix| int8_t mat[25]|
|mem_opt_t->o_del|option|int|
|mem_opt_t->e_del|option|int|
|mem_opt_t->o_ins|option|int|
|mem_opt_t->e_ins|option|int|
|unit_8_t *pac|reference sequence|unit_8_t*|
|[bntseq_t](https://github.com/lh3/bwa/blob/master/bntseq.h#L56)->l_pac|length of referenve sequence|int64_t|
|mem_pestat_t->low|statistic of the insert size|int*4|
|mem_pestat_t->high|statistic of the insert size|int*4|
|mem_pestat_t->failed|statistic of the insert size|int*4|
|[mem_alnreg_t](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem.h#L77)->rb|position of the align region|int64_t|
|mem_alnreg_t->rid|chr name of the reference|int|
|mem_alnreg_t->is_alt|?? ```int n_comp:30, is_alt:2;```|int|
|l_ms|length of query sequence|int|
|ms|query sequence|const uint8_t*|
|mem_alnreg_v->mem_alnreg_t->rb|position of the align region|int64_t*(mem_alnreg_v->n)|
|mem_alnreg_v->mem_alnreg_t->score|score|int*(mem_alnreg_v->n)|

### List of All variable changed
|variable|description|
|------------|------------|
|mem_alnreg_v| new alignment regions|



### NOTE
*    if mate 1 came from the Watson strand, mate 2 very likely came from the Crick strand and vice versa."
*   Watson strand /Crick strand =FR RF是相對的 沒有誰一定是F ，所以統一都先把read1翻正 然後F R 分別代表左邊及右邊的方向