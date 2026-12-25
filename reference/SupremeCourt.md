# Voting Patterns in the Second Rehnquist U.S. Supreme Court

Contains a (a subset of the) decisions for the stable 8-yr period
1995-2002 of the second Rehnquist Supreme Court. Decisions are
aggregated to the joint probability for disagreement between judges.

## Format

`SupremeCourt` is square, symmetric 9-by-9 matrix with the joint
probability for disagreement.

`SupremeCourt_dist` is the same data as a `dist` object.

## References

Sirovich, L. (2003). A pattern analysis of the second Rehnquist U.S.
Supreme Court. *Proceedings of the National Academy of Sciences of the
United States of America,* **100**, 7432-7437.
[doi:10.1073/pnas.1132164100](https://doi.org/10.1073/pnas.1132164100)

## See also

Other data:
[`Chameleon`](https://michael.hahsler.net/seriation/reference/Chameleon.md),
[`Irish`](https://michael.hahsler.net/seriation/reference/Irish.md),
[`Munsingen`](https://michael.hahsler.net/seriation/reference/Munsingen.md),
[`Psych24`](https://michael.hahsler.net/seriation/reference/Psych24.md),
[`Townships`](https://michael.hahsler.net/seriation/reference/Townships.md),
[`Wood`](https://michael.hahsler.net/seriation/reference/Wood.md),
[`Zoo`](https://michael.hahsler.net/seriation/reference/Zoo.md),
[`create_lines_data()`](https://michael.hahsler.net/seriation/reference/create_lines_data.md),
[`is.robinson()`](https://michael.hahsler.net/seriation/reference/is.robinson.md)

## Author

Michael Hahsler

## Examples

``` r
data("SupremeCourt")

# a matrix with joint probability of disagreement
SupremeCourt_dist
#>            Breyer Ginsburg Kennedy OConnor Rehnquist  Scalia  Souter Stevens
#> Ginsburg  0.11966                                                           
#> Kennedy   0.25000  0.26709                                                  
#> OConnor   0.20940  0.25214 0.15598                                          
#> Rehnquist 0.29915  0.30769 0.12179 0.16239                                  
#> Scalia    0.35256  0.36966 0.18803 0.20726   0.14316                        
#> Souter    0.11752  0.09615 0.24790 0.22009   0.29274 0.33761                
#> Stevens   0.16239  0.14530 0.32692 0.32906   0.40171 0.43803 0.16880        
#> Thomas    0.35897  0.36752 0.17735 0.20513   0.13675 0.06624 0.33120 0.43590

# show judges in original alphabetical order
dissplot(SupremeCourt_dist, order = "Identity")


# reorder judges using seriation based on similar decisions
o <- seriate(SupremeCourt_dist)
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1             9         Spectral

dissplot(SupremeCourt_dist, order = o)


# Use optimal leaf ordering (hierarchical clustering with reordering)
# which uses a dendrogram
o <- seriate(SupremeCourt_dist, method = "OLO_single")
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1             9       OLO_single

plot(get_hclust(o))


# Use multi-dimensional scaling 
o <- seriate(SupremeCourt_dist, method = "sammon")
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1             9   Sammon_mapping

dissplot(SupremeCourt_dist, order = o)


# scaling also provides a configuration
plot_config(o)
```
