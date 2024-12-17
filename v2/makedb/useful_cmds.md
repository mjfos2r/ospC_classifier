# Useful shell commmands used in this section of the analysis:

## cmd to pull all types from headers and output as list:
```{bash}
cat {output_clusters.fasta} | grep ">" | sed 's/.*-\(.*\)/\1/' | sort | uniq
```
## ... more?