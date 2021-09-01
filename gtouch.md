File contents (generated with k=3): 

```bash
AAATTTA TTTTTTTTAAATTTA
AAATTTA GGGGAAATTTA
GGG GGGGAAAAAAA
CCAAA CCA
```

Reverse complements are not considered. All k-mers in unitigs and all segment/read are substrings of reference.
 
Contains 2 columns separated by " " (space).   
Column 1: unitig (directed).   
Column 2: a substring (i.e. segment/simulated read) of reference genome that contains at least one k-mer of the unitig (column 1).   
 
Grouped by column 1: That means if you want all the substrings touching unitig AAAAAAA, then start with first occurrence of AAAAAAA in column 1, and then scan subsequent lines untill you get a different unitig (i.e. GGG in the example). That gives you list of all substrings touching at least a k-mer from the unitig.
