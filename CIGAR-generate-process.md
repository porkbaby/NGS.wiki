# CIGAR generate process
###  ksw_global2
-    compute global score
-    compute NM(Edit distance= number of mismatch + number of gap)
-    genearte cigar

        -    *EX:
cigar = [500000,400001,110000]
explanation: 50 match, 20 insertion, 30 deletion
nciger=3*
### bwa_gen_cigar2 
-    append MD to CIGAR


        -    *EX:
new cigar=[500000,400001,110000,1, T, 2, T, 5, C, 8, T...]
explanation:mismatch occur at 1, 2, 5, 8 ...,and the corresponding ref base is T, T, C, T ....
NM=4*
### mem_reg2aln
-    squeeze out leading or trailing deletions
-    add soft clipping to CIGAR(```if (qb != 0 || qe != l_query)```)
        -    Soft Clipping:  the clipped nucleotides are present in the read.
        -    Hard Clipping: the clipped nucleotides are not present in the read.
        -    soft clip example:![](https://i.imgur.com/RrG1rKZ.jpg)
        -    *EX:
new cigar=[050011,500000,400001,110000,100011,1, T, 2, T, 5, C, 8, T...]
explanation: soft clip on both 5(length5) and 3(length10)*
### mem_aln2sam
-    call add_cigar to add cigar to the sam file
        -    transform [500000,400001,110000] into 50M40D11I