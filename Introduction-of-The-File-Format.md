Introduction of The File Format
===
# Stucture of Code 
![](https://i.imgur.com/RiOjB0l.png)
## [struct bntseq_t](https://github.com/lh3/bwa/blob/master/bntseq.h#L56)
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
## [struct bntamb1_t](https://github.com/lh3/bwa/blob/master/bntseq.h#L54)
```c 
typedef struct {
    int64_t offset;
    int32_t len;
    char amb; 
} bntamb1_t;
```

## [struct bntann1_t](https://github.com/lh3/bwa/blob/master/bntseq.h#L41)
```c 
typedef struct { 
    int64_t offset; 
    int32_t len;
    int32_t n_ambs;
    uint32_t gi; 
    int32_t is_alt;
    char *name,
    *anno; 
} bntann1_t;
```

# .amb 
`.amb` is text file, to record appearance of N (or other non-ATGC) in the ref fasta.


## [struct bntamb1_t](https://github.com/lh3/bwa/blob/master/bntseq.h#L54)
```c 
typedef struct {
    int64_t offset;
    int32_t len;
    char amb; 
} bntamb1_t;
```

## Example:
| row # | data |
| -------- | -------- |
| 1| 3105715063  258     944 |
| 2 | 0 10000 N|
| 3     | 207666 50000 N  |
| 4     | 297968 50000 N    |
| 5     | 535988 50000 N   |
| ...  | ...   |
| ...    | ...   |

## Description

### Row 1 : header of the file

|| Column 1 | Column 2 | Column 3 |
|--------| -------- | -------- | -------- |
|data| 3105715063| 2580| 944 |
|corresponding code| bntseq_t->l_pac | bntseq_t->n_seqs| bntseq_t->n_holes|
|explaination| # of bp stored in .pac file, equal to __4*(size of .pac file)__   | how many ref sequences have been recorded, which is euqal to **((the row # in .ann files)-1)/2**   | how many ambiguities happen ,which is euqal to **(the row # in .amb files)-1** |

### Row 2 3 4...:

|| Column 1 | Column 2 | Column 3 |
|--------| -------- | -------- | -------- |
|data| 0     | 10000    | N    |
|corresponding code|bntamb1_t->offset  | bntamb1_t->length| bntamb1_t->amb|
|explaination|   offset |length of ambiguity    | type of ambiguity  |



# .ann 

`.ann` is text file, to record ref sequences, name, length, etc.


## [struct bntann1_t](https://github.com/lh3/bwa/blob/master/bntseq.h#L41)
```c 
typedef struct { 
    int64_t offset; 
    int32_t len;
    int32_t n_ambs;
    uint32_t gi; 
    int32_t is_alt;
    char *name,
    *anno; 
} bntann1_t;
```
## Example:
| row # | data |
| -------- | -------- |
| 1   | 3105715063 2580 11     |
| 2     | 0 chr1 (null)     |
| 3     | 0 248956422 166     |
| 4     | 0 chr2 (null)     |
| 5     | 248956422 242193529 26     |
| 6     | 0 chr2 (null)     |
| 7     | 491149951 198295559 22     |
| ...   | ...    |
| ...    | ...     |

## Description

### Row 1 : header of the file

|| Column 1 | Column 2 | Column 3 |
|--------| -------- | -------- | -------- |
|data| 3105715063     | 2580     | 11     |
|corresponding code| bntseq_t->l_pac | bntseq_t->n_seqs| bntseq_t->seed|
|explaination| # of bp stored in .pac file, equal to  **4\*(size of .pac file)**   |how many ref sequences have been recorded, which is euqal to **((the row # in .ann files)-1)/2**    |   ??? |

### Row 2 4 6...:

|| Column 1 | Column 2 | Column 3 |
|--------| -------- | -------- | -------- |
|data| 0     | chr1     | (null)     |
|corresponding code|bntann1_t->gi  | bntann1_t->*name| bntann1_t->*anno|
|explaination|  ???  | name of the chr   | annotation (default is (null))  |

### Row 3 5 7...:

|| Column 1 | Column 2 | Column 3 |
|--------| -------- | -------- | -------- |
|data| 0     | 248956422     | 166     |
|corresponding code|bntann1_t->offset  | bntann1_t->len| bntann1_t->n_ambs|
|explaination|  offset  | length of the chr   | number of ambiguities  |


**P.S: the offset in line 5 would be the offset in line 3 pluse the length in line 3**
 



# .pac 

`.pac` is binary, packaged sequence (four base pairs encode one byte). It is 1/4 of fasta size 
A 0 (00) C 1 (01) G 2 (10) T 3 (11)
EX: 0x 00 00 00 00 gives you AAAA.


## Example: (using **xxd -b** command to view the files)
| row # | column1 |column2 |column3 |column4 |column5 |column6 |column7 |column8 |
| -------- | -------- | -------- | -------- | -------- | -------- | -------- | -------- | -------- |
| 1   | 00000000: |01101010|00000100|10011101|11010111|11100010|01110111|j....w|
|2|00000006:|10111010|10111000|11101010|11100001|11010111|10000000|......|
| ...   | ...    |
| ...    | ...     |

## Description


|  | column1 |column2 |column3 |column4 |column5 |column6 |column7 |column8 |
| -------- | -------- | -------- | -------- | -------- | -------- | -------- | -------- | -------- |
|data|00000000:|01101010|00000100|10011101|11010111|11100010|01110111|j....w|
|description|offset, count how many bytes has been used|CGGG|AACA|GCTC|TCCT|TGAG|CTCT|correspnding six ASCII codes|

# .bwt 

`.bwt` is binary, the Burrows-Wheeler transformed sequence.

# .sa 

`.sa` is binary, suffix array index.
# .fa 

**FASTA format**, a text-based format for representing either nucleotide sequences
## Code:
### [typedef kseq_t](https://github.com/lh3/bwa/blob/master/kseq.h#L217)
```c
#define __KSEQ_TYPE(type_t)						\
	typedef struct {							\
		kstring_t name, comment, seq, qual;		\
		int last_char;							\
		kstream_t *f;							\
	} kseq_t;
```
### [typedef kstring_t](https://github.com/lh3/bwa/blob/master/kstring.h#L16)
```c
typedef struct __kstring_t {
	size_t l, m; // l:length,
    //mrecord the memory has been allocated 
	char *s; //store the string ^^
} kstring_t;
```
## Example:
**>gi|25|emb|X53813.1| Blue Whale heavy satellite DNA**
TAGTTATTCAACCTATCCCACTCTCTAGATACCCCTTAGCACGTAAAGGAATATTATTTGGGGGTCCAGC
CATGGAGAATAGTTTAGACACTAGGATGAGATAAGGAACACACCCATTCTAAAGAAATCACATTAGGATT
..................
## Description
**>gi|25|emb|X53813.1| Blue Whale heavy satellite DNA**

The description line (defline) or header line, which begins with '>',

**ACACAATGTGTGTGTGTGTGTTGGTG........**
the data of sequences


| Codes | data | description |
| -------- | -------- | -------- |
|**kseq_t->name**     |gi\|25\|emb\|X53813.1\|     | name     |
|**kseq_t->comment**    | Blue Whale heavy satellite DNA     |comment     |
| **kseq_t->seq**     |ATCG     | ATCG     |
| **kseq_t->qual**     |    | for FASTQ   |
