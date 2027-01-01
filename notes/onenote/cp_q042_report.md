WROTE Q800 -> ch01:cp-q800
DUP Q799 -> ch01:[20250102#13] (unlabelled qa: proves source coding theorem achievability and converse)
WROTE Q801 -> ch02:cp-q801
DUP Q802 -> ch02:[20250123#57] / [20250123#66] (unlabelled qa: universal coding by types)
WROTE Q803 -> ch01:cp-q803
DUP Q804 -> ch17:sw-ach
WROTE Q805 -> ch01:cp-q805
WROTE Q806 -> ch01:cp-q806
WROTE Q807 -> ch21:cp-q807
WROTE Q808 -> ch21:cp-q808
WROTE Q809 -> ch04:cp-q809
WROTE Q810 -> ch04:cp-q810
DUP Q811 -> cp-q810 (staged, ch04; also ch08 [Assignment-7.1#357])
DUP Q812 -> ch04:cp-q810
WROTE Q813 -> ch04:cp-q813
DUP Q814 -> ch04:[20250305#162]/[20250305#163] (unlabelled qa)
DUP Q815 -> ch17:sw-ach
WROTE Q816 -> ch04:cp-q816
DUP Q817 -> ch04:iq-3
WROTE Q818 -> ch04:cp-q818
DUP Q819 -> ch05:q170 (also ch04:cp-p400 for the 3-variable case)
WROTE Q820 -> ch04:cp-q820
DUP Q821 -> ch07:q-rdach
DUP Q822 -> ch04:[20250305#162]/[20250305#163]
WROTE Q823 -> ch04:cp-q823
Counts: WROTE 14, DUP 11, SKIP 0. Numbers verified in cp_q042_verify.py.
Corrections to source answers: Q805 source omitted the flag bit (rate H+eps+2/n); finite-n length stated with o(sqrt n) kept. Q809 source garbled; the typicality definition reconstructed. Q813 conditional bounds use 2*eps (weak typicality), source said approximately.
Caveats: the Q808 statement on Brotli/Zstandard internals is from memory at the level of architecture only; the experiment used zlib/bz2/lzma (zstd not available). Several existing qa blocks carry no \label, so DUP targets are given by notebook tag.
