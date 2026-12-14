# Lesson 2: a function = a reusable tool
def gc_percent(seq):
    seq = seq.upper()                      # so "atgc" and "ATGC" both work
    gc = sum(1 for b in seq if b in "GC")  # count G or C, in one line
    return gc / len(seq) * 100

seq = "Gcgcagcacagctagatcta"
print("length:", len(seq))
print("GC %:", gc_percent(seq))
