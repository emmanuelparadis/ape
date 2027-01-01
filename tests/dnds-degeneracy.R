library(ape)

## Regression test for GitHub issue #158. The expected categories are
## computed from the NCBI genetic codes, without using ape::trans():
## https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
## Codons are in T, C, A, G order, with the third base varying fastest.
bases <- c("T", "C", "A", "G")
codons <- with(expand.grid(third = bases, second = bases, first = bases,
                          stringsAsFactors = FALSE),
               paste0(first, second, third))
aminoAcids <- c(
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
    "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
)
X <- as.DNAbin(do.call(rbind, strsplit(codons, "")))

for (code in 1:6) {
    aa <- setNames(strsplit(aminoAcids[code], "")[[1L]], codons)
    expected <- matrix(0L, 64L, 3L)
    for (i in seq_along(codons)) {
        for (pos in 1:3) {
            alternatives <- rep(codons[i], 4L)
            substring(alternatives, pos, pos) <- bases
            ## Count equal translations (including the original codon);
            ## threefold sites are grouped with twofold sites in dnds().
            matches <- sum(aa[alternatives] == aa[codons[i]])
            expected[i, pos] <- c(0L, 2L, 2L, 4L)[matches]
        }
    }
    observed <- dnds(X, code = code, quiet = TRUE, return.categories = TRUE)
    stopifnot(identical(observed, expected))
}
