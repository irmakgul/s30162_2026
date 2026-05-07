import random

# Validates integer input within given range
def validate_positive_int(prompt: str, min_val: int = 1, max_val: int = 100000) -> int:
    """Gets an integer from the user in a range. In case of an error, repeats the question."""
    while True:
        value = input(prompt)

        # Check if input is numeric
        if not value.isdigit():
            print(f"Error: value must be an integer in the range [{min_val}, {max_val}].")
            continue

        value = int(value)

        # Check range
        if value < min_val or value > max_val:
            print(f"Error: value must be an integer in the range [{min_val}, {max_val}].")
            continue
        return value

# Generates random DNA sequence
def generate_sequence(length: int) -> str:
    """Returns a random DNA sequence of the specified length."""
    nucleotides = ["A", "C", "G", "T"]

    # Randomly pick nucleotides
    return "".join(random.choice(nucleotides) for _ in range(length))


# Calculates nucleotide percentages and GC content
def calculate_stats(sequence: str) -> dict:
    """Returns a dictionary of sequence statistics."""
    clean_seq = "".join([c for c in sequence if c in "ACGT"])
    total = len(clean_seq)

    stats = {}

    # Count each nucleotide
    for n in "ACGT":
        stats[n] = (clean_seq.count(n) / total) * 100

    # Calculate GC content
    gc = (clean_seq.count("G") + clean_seq.count("C")) / total * 100
    stats["gc_ratio_A"] = gc

    return stats


# Inserts user name into sequence
def insert_name(sequence: str, name: str) -> str:
    """Inserts a name at a random position in the sequence. Name is written in lowercase letters."""
    pos = random.randint(0, len(sequence))

    # Insert lowercase name
    return sequence[:pos] + name.lower() + sequence[pos:]


# Formats sequence into FASTA format
def format_fasta(seq_id: str, description: str, sequence: str, line_width: int = 80) -> str:
    """Returns a formatted FASTA record as a string."""
    header = f">{seq_id}"

    if description:
        header += f" {description}"

    # Split sequence into fixed-width lines
    lines = [sequence[i:i + line_width] for i in range(0, len(sequence), line_width)]

    return header + "\n" + "\n".join(lines)


# Finds motif positions in sequence
def find_motif(sequence: str, motif: str):
    """Finds all positions of a motif in the sequence using 1-based indexing."""
    seq = sequence.upper()
    motif = motif.upper()
    positions = []

    # Sliding search
    for i in range(len(seq) - len(motif) + 1):
        if seq[i:i + len(motif)] == motif:
            positions.append(i + 1)

    return positions


# Generates complementary sequence
def complement_sequence(sequence: str) -> str:
    """Returns the complementary DNA sequence."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    clean = "".join([c for c in sequence if c in "ACGT"])

    return "".join(comp[c] for c in clean)

# Generates reverse complement
def reverse_complement(sequence: str) -> str:
    """Returns the reverse complementary DNA sequence."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    clean = "".join([c for c in sequence if c in "ACGT"])

    return "".join(comp[c] for c in reversed(clean))

# Converts DNA to mRNA
def transcribe_to_mrna(sequence: str) -> str:
    """Returns an mRNA sequence by replacing T with U."""
    clean = "".join([c for c in sequence if c in "ACGT"])

    return clean.replace("T", "U")

# Sliding window GC content
def sliding_gc(sequence: str, window: int):
    """Calculates GC content in a sliding window along the sequence."""
    clean = "".join([c for c in sequence if c in "ACGT"])
    results = []

    for i in range(len(clean) - window + 1):
        part = clean[i:i + window]
        gc = (part.count("G") + part.count("C")) / window * 100
        results.append((i + 1, gc))

    return results

# Saves sliding GC results to CSV file
def save_sliding_gc_csv(results, filename: str):
    """Saves sliding GC results to a CSV file."""
    with open(filename, "w") as f:
        f.write("start_position,gc_content\n")

        for pos, gc in results:
            f.write(f"{pos},{gc:.2f}\n")


# main
def main():
    """Runs the program."""
    length = validate_positive_int("Enter sequence length: ")

    # Validate ID
    while True:
        seq_id = input("Enter sequence ID: ")

        if " " in seq_id or seq_id == "":
            print("Error: ID cannot contain whitespace.")
        else:
            break

    description = input("Enter a description of the sequence: ")
    name = input("Enter your name: ")

    # Generate sequence
    sequence = generate_sequence(length)

    # Insert name visually
    sequence_with_name = insert_name(sequence, name)

    # Calculate statistics
    stats = calculate_stats(sequence)

    # Additional sequences
    comp_seq = complement_sequence(sequence)
    rev_comp_seq = reverse_complement(sequence)
    mrna_seq = transcribe_to_mrna(sequence)

    # Format FASTA records
    fasta_text = format_fasta(seq_id, description, sequence_with_name)
    fasta_text += "\n" + format_fasta(seq_id + "_complement", "Complementary sequence", comp_seq)
    fasta_text += "\n" + format_fasta(seq_id + "_reverse_complement", "Reverse complementary sequence", rev_comp_seq)
    fasta_text += "\n" + format_fasta(seq_id + "_mRNA", "mRNA sequence", mrna_seq)
    fasta_text += "\n\n# EOF_1\n"

    # Save to file
    filename = f"{seq_id}.fasta"

    with open(filename, "w") as f:
        f.write(fasta_text)

    print(f"\nSequence saved to file: {filename}\n")

    # Print stats
    print(f"Sequence statistics (n={length}):")

    for n in "ACGT":
        print(f"{n}: {stats[n]:.2f}%")

    print(f"GC-content: {stats['gc_ratio_A']:.2f}%")

    # Motif search
    motif = input("\nEnter motif to search: ")
    positions = find_motif(sequence, motif)

    print("Motif positions:", positions if positions else "Not found")

    # Reverse complement
    print("\nComplementary sequence:")
    print(comp_seq)

    print("\nReverse complement:")
    print(rev_comp_seq)

    # mRNA conversion
    print("\nmRNA sequence:")
    print(mrna_seq)

    # Sliding GC
    window = validate_positive_int("\nEnter window size: ", 1, length)
    results = sliding_gc(sequence, window)

    csv_filename = f"{seq_id}_sliding_gc.csv"
    save_sliding_gc_csv(results, csv_filename)

    print(f"\nSliding GC results saved to file: {csv_filename}")

    print("\nSliding GC (first 10 results):")

    for pos, gc in results[:10]:
        print(f"Position {pos}: {gc:.2f}%")

if __name__ == "__main__":
    main()
