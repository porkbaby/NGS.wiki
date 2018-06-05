# [mem_pestat](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L46)
```c
void mem_pestat(const mem_opt_t *opt, int64_t l_pac, int n, const mem_alnreg_v *regs, mem_pestat_t pes[4])
```
```c
#define MIN_RATIO     0.8
#define MIN_DIR_CNT   10
#define MIN_DIR_RATIO 0.05
#define OUTLIER_BOUND 2.0
#define MAPPING_BOUND 3.0
#define MAX_STDDEV    4.0
```
### List of All variable used
|variable|description|type|
|------------|------------|------------------|
|MIN_RATIO|see above||
|MIN_DIR_CNT|||
|OUTLIER_BOUND|||
|MAX_STDDEV|||
|MAPPING_BOUND|||
|MIN_DIR_RATIO|||
|mem_opt_t->max_ins|option|int|
|mem_opt_t|called by [cal_sub](https://github.com/geniusphil/bwa_fpga/blob/master/bwa-0.7.17_original/bwamem_pair.c#L59)  use opt->mask_level (float)|struct|
|n|number of reads|int|
|l_pac|length of reference genome|int64_t|
|mem_alnreg_v->mem_alnreg_t->rid|chr name of the reference|int*(mem_alnreg_v->n)|
|mem_alnreg_v->mem_alnreg_t->rb|position of the align region|int64_t*(mem_alnreg_v->n)|
|mem_alnreg_v->mem_alnreg_t->score|score|int*(mem_alnreg_v->n)|

### List of All variable changed
|variable|description|
|------------|------------|
|mem_pestat_t pes[4]| new statisticas|