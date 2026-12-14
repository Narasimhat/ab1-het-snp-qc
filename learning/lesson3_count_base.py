# Lesson 3: count one base with a function
def count_base(seq, base):
    seq = seq.upper()
    base = base.upper()
    count = 0
    for b in seq:          # for each base in the sequence...
        if b == base:      # ...if it matches the one we want...
            count = count + 1   # ...add one
    return count

# Tests where we already know the answer (like a positive control)
print(count_base("GATTACA", "A"))   # expect 3
print(count_base("GATTACA", "T"))   # expect 2
print(count_base("GATTACA", "g"))   # expect 1  (lowercase works)
print(count_base("GATTACA", "N"))   # expect 0  (not present)
