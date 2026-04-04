[![Java CI with Maven](https://github.com/BetelgeuseBugFixer/2bitDNAString/actions/workflows/maven.yml/badge.svg)](https://github.com/BetelgeuseBugFixer/2bitDNAString/actions/workflows/maven.yml)
# LongDnaString


A high-performance Java library for memory-efficient DNA sequence storage and manipulation. By utilizing a two-bit encoding scheme, this project reduces the memory footprint of DNA sequences by 75% compared to standard byte arrays or Strings.

---
## The Core Concept

Standard DNA representation uses 8 bits (one byte) per nucleotide. Since DNA only consists of four bases—Adenine (A), Cytosine (C), Guanine (G), and Thymine (T)—we only need 2 bits of information to represent each base.

This library packs 32 bases into a single 64-bit long, allowing for extremely dense storage and the use of bitwise operations for high-speed string manipulation.

## Encoding Mapping

Based on the relevant bits (2nd and 3rd) of the standard ASCII/byte representation, the bases are mapped as follows:

- A = 00

- C = 01

- T = 10

- G = 11

## Build & Test

### Setup
```bash
mvn clean install
mvn test
```
### Small Example
````Java
LongDnaString dna1 = new LongDnaString("ACGTGTGAT");
LongDnaString dna2 = new LongDnaString("ACGATCGCC");
LongDnaString combined = dna1.add(dna2);
````

## Inspiration & Credits
This project was inspired by the research on perfect hashing for DNA sequences conducted by Abdullah Ammar Karcioglu and Hasan Bulut.

> **Reference:**
> Karcioglu, A. A., & Bulut, H. (2021). *Improving hash-q exact string matching algorithm with perfect hashing for dna sequences*. Computers in Biology and Medicine, 131:104292.

