# Lesson 1: Python as a lab protocol
sequence = "ATGGCGTACGTT"          # a variable = a labelled tube

gc = 0                              # a counter starting at zero
for base in sequence:               # a loop = "for each base, in order..."
    if base == "G" or base == "C":  # a decision = "if it is G or C..."
        gc = gc + 1                 # ...add one

print("GC %:", gc / len(sequence) * 100)
