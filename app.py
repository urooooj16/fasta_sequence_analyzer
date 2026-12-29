
import streamlit as st
import pandas as pd
import matplotlib.pyplot as plt

from Bio import SeqIO
from Bio.Seq import Seq
from io import StringIO


# ==========================================
# 1. PAGE CONFIGURATION
# ==========================================

st.set_page_config(
    page_title="FASTA Sequence Analyzer",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 FASTA Sequence Analyzer")

st.write(
    "A Python-based bioinformatics application "
    "for processing and analysing DNA sequences."
)

st.divider()


# ==========================================
# 2. SIDEBAR AND FILE UPLOAD
# ==========================================

st.sidebar.title("Navigation")
st.sidebar.write("Upload your FASTA file.")

uploaded_file = st.sidebar.file_uploader(
    "Choose a FASTA file",
    type=["fasta", "fa", "fna", "txt"]
)


# ==========================================
# 3. FUNCTIONS
# ==========================================

def calculate_composition(sequence):
    sequence = sequence.upper()

    return {
        "A": sequence.count("A"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
        "C": sequence.count("C")
    }


def calculate_gc(sequence):
    sequence = sequence.upper()
    valid_bases = [b for b in sequence if b in "ATGC"]

    if not valid_bases:
        return 0

    gc = valid_bases.count("G") + valid_bases.count("C")

    return (gc / len(valid_bases)) * 100


def calculate_at(sequence):
    sequence = sequence.upper()
    valid_bases = [b for b in sequence if b in "ATGC"]

    if not valid_bases:
        return 0

    at = valid_bases.count("A") + valid_bases.count("T")

    return (at / len(valid_bases)) * 100


def validate_sequence(sequence):
    return all(base in "ATGC" for base in sequence.upper())


def find_codons(sequence):
    sequence = sequence.upper()

    start_positions = []
    stop_positions = []

    start_codon = "ATG"
    stop_codons = ["TAA", "TAG", "TGA"]

    for i in range(len(sequence) - 2):
        codon = sequence[i:i + 3]

        if codon == start_codon:
            start_positions.append(i + 1)

        if codon in stop_codons:
            stop_positions.append((codon, i + 1))

    return start_positions, stop_positions


# ==========================================
# 4. FASTA FILE READING
# ==========================================

if uploaded_file is not None:

    try:
        content = uploaded_file.getvalue().decode("utf-8-sig")

        # Remove blank lines and spaces
        lines = [
            line.strip()
            for line in content.splitlines()
            if line.strip()
        ]

        if not lines:
            st.error("The uploaded file is empty.")
            st.stop()

        # Check that the file starts with a FASTA header
        if not lines[0].startswith(">"):
            st.error(
                "Invalid FASTA format. "
                "Every FASTA file must begin with a header starting with >."
            )

            st.subheader("Content received by the application")
            st.code(content)
            st.stop()

        # Prepare cleaned content
        clean_content = "\n".join(lines)

        # Parse FASTA records
        records = list(
            SeqIO.parse(StringIO(clean_content), "fasta")
        )

        if not records:
            st.error("No FASTA sequences were found.")
            st.stop()

    except UnicodeDecodeError:
        st.error("Unable to read this file. Please use a UTF-8 text FASTA file.")
        st.stop()

    except Exception as e:
        st.error(f"Error reading FASTA file: {e}")
        st.stop()


    # ==========================================
    # 5. EXTRACT SEQUENCES
    # ==========================================

    sequences = {}

    for record in records:
        sequences[record.id] = str(record.seq).upper()

    st.success("FASTA file uploaded and read successfully!")

    st.header("1. File Overview")

    col1, col2, col3 = st.columns(3)

    col1.metric("Total Sequences", len(records))
    col2.metric("File Name", uploaded_file.name)

    total_bases = sum(len(seq) for seq in sequences.values())
    col3.metric("Total Nucleotides", total_bases)

    st.divider()


    # ==========================================
    # 6. SEQUENCE INFORMATION
    # ==========================================

    st.header("2. Sequence Information")

    for record in records:

        seq = str(record.seq).upper()

        with st.expander(record.id):

            st.write("**Description:**", record.description)
            st.write("**Sequence:**", seq)
            st.write("**Length:**", len(seq), "nucleotides")

            if validate_sequence(seq):
                st.success("Valid DNA sequence")
            else:
                st.warning(
                    "Sequence contains characters other than A, T, G and C."
                )


    # ==========================================
    # 7. SEQUENCE ANALYSIS
    # ==========================================

    st.header("3. Sequence Analysis")

    selected_id = st.selectbox(
        "Select a sequence to analyse",
        list(sequences.keys())
    )

    selected_sequence = sequences[selected_id]

    composition = calculate_composition(selected_sequence)

    gc_percentage = calculate_gc(selected_sequence)
    at_percentage = calculate_at(selected_sequence)

    col1, col2, col3 = st.columns(3)

    col1.metric("Sequence Length", len(selected_sequence))
    col2.metric("GC Content", f"{gc_percentage:.2f}%")
    col3.metric("AT Content", f"{at_percentage:.2f}%")

    st.subheader("Nucleotide Composition")

    composition_df = pd.DataFrame(
        list(composition.items()),
        columns=["Nucleotide", "Count"]
    )

    st.dataframe(composition_df, use_container_width=True)

    st.divider()


    # ==========================================
    # 8. DNA SEQUENCE OPERATIONS
    # ==========================================

    st.header("4. DNA Sequence Operations")

    tab1, tab2, tab3 = st.tabs([
        "Complement",
        "Reverse Complement",
        "Transcription"
    ])

    with tab1:
        st.write("Complementary DNA strand:")
        st.code(str(Seq(selected_sequence).complement()))

    with tab2:
        st.write("Reverse complementary DNA strand:")
        st.code(str(Seq(selected_sequence).reverse_complement()))

    with tab3:
        st.write("Transcribed RNA sequence:")
        st.code(str(Seq(selected_sequence).transcribe()))


    # ==========================================
    # 9. PROTEIN TRANSLATION
    # ==========================================

    st.header("5. Protein Translation")

    if validate_sequence(selected_sequence):

        protein = Seq(selected_sequence).translate(to_stop=True)

        st.write("Translated protein sequence:")
        st.code(str(protein))

    else:
        st.warning(
            "Translation is unavailable because the sequence "
            "contains invalid DNA characters."
        )


    # ==========================================
    # 10. START AND STOP CODONS
    # ==========================================

    st.header("6. Start and Stop Codon Identification")

    starts, stops = find_codons(selected_sequence)

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Start Codons (ATG)")
        st.write("Number found:", len(starts))
        st.write("Positions:", starts if starts else "None found")

    with col2:
        st.subheader("Stop Codons")
        st.write("Number found:", len(stops))
        st.write("Codons and positions:", stops if stops else "None found")


    # ==========================================
    # 11. MOTIF SEARCH
    # ==========================================

    st.header("7. Motif Searching")

    motif = st.text_input(
        "Enter a DNA motif to search for (e.g. ATG)"
    ).strip().upper()

    if motif:

        if not all(base in "ATGC" for base in motif):
            st.error("Please enter a valid DNA motif using A, T, G and C.")

        else:
            positions = []
            start = 0

            while True:
                position = selected_sequence.find(motif, start)

                if position == -1:
                    break

                positions.append(position + 1)
                start = position + 1

            st.write("Number of occurrences:", len(positions))
            st.write("Positions:", positions if positions else "No matches found.")


    # ==========================================
    # 12. SEQUENCE COMPARISON
    # ==========================================

    st.header("8. Sequence Comparison")

    if len(sequences) >= 2:

        comparison_ids = list(sequences.keys())

        seq1_id = st.selectbox(
            "First sequence",
            comparison_ids,
            key="seq1"
        )

        seq2_id = st.selectbox(
            "Second sequence",
            comparison_ids,
            index=1,
            key="seq2"
        )

        seq1 = sequences[seq1_id]
        seq2 = sequences[seq2_id]

        if st.button("Compare Sequences"):

            if seq1_id == seq2_id:
                st.warning("Please select two different sequences.")

            else:
                matching_positions = sum(
                    a == b for a, b in zip(seq1, seq2)
                )

                compared_positions = min(len(seq1), len(seq2))

                similarity = (
                    matching_positions / compared_positions * 100
                    if compared_positions > 0 else 0
                )

                st.metric(
                    "Matching Positions",
                    matching_positions
                )

                st.metric(
                    "Positional Similarity",
                    f"{similarity:.2f}%"
                )

                st.write("Length of first sequence:", len(seq1))
                st.write("Length of second sequence:", len(seq2))

                st.caption(
                    "This is a simple position-by-position comparison. "
                    "It does not perform sequence alignment."
                )

    else:
        st.info("Upload at least two sequences to compare them.")


    # ==========================================
    # 13. DATA VISUALIZATIONS
    # ==========================================

    st.header("9. Data Visualizations")

    # Nucleotide composition chart
    st.subheader("Nucleotide Composition")

    fig1, ax1 = plt.subplots()

    ax1.bar(
        list(composition.keys()),
        list(composition.values())
    )

    ax1.set_xlabel("Nucleotide")
    ax1.set_ylabel("Count")
    ax1.set_title("Nucleotide Composition")

    st.pyplot(fig1)
    plt.close(fig1)


    # GC and AT comparison
    st.subheader("GC and AT Content Comparison")

    gc_values = [
        calculate_gc(seq) for seq in sequences.values()
    ]

    at_values = [
        calculate_at(seq) for seq in sequences.values()
    ]

    comparison_df = pd.DataFrame({
        "Sequence": list(sequences.keys()),
        "GC Percentage": gc_values,
        "AT Percentage": at_values
    })

    st.dataframe(comparison_df, use_container_width=True)

    fig2, ax2 = plt.subplots()

    x = range(len(sequences))
    width = 0.35

    ax2.bar(
        [i - width / 2 for i in x],
        gc_values,
        width,
        label="GC%"
    )

    ax2.bar(
        [i + width / 2 for i in x],
        at_values,
        width,
        label="AT%"
    )

    ax2.set_xticks(list(x))
    ax2.set_xticklabels(list(sequences.keys()), rotation=30)
    ax2.set_ylabel("Percentage")
    ax2.set_title("GC and AT Content")
    ax2.legend()

    st.pyplot(fig2)
    plt.close(fig2)


    # Sequence length chart
    st.subheader("Sequence Length Distribution")

    lengths = [len(seq) for seq in sequences.values()]

    fig3, ax3 = plt.subplots()

    ax3.bar(list(sequences.keys()), lengths)

    ax3.set_xlabel("Sequence")
    ax3.set_ylabel("Length (nucleotides)")
    ax3.set_title("Sequence Length Distribution")

    plt.xticks(rotation=30)

    st.pyplot(fig3)
    plt.close(fig3)


    # ==========================================
    # 14. EXPORT RESULTS
    # ==========================================

    st.header("10. Export Results")

    export_data = []

    for sequence_id, seq in sequences.items():

        comp = calculate_composition(seq)

        export_data.append({
            "Sequence ID": sequence_id,
            "Length": len(seq),
            "A": comp["A"],
            "T": comp["T"],
            "G": comp["G"],
            "C": comp["C"],
            "GC Percentage": round(calculate_gc(seq), 2),
            "AT Percentage": round(calculate_at(seq), 2)
        })

    results_df = pd.DataFrame(export_data)

    csv_data = results_df.to_csv(index=False)

    st.download_button(
        label="Download Results as CSV",
        data=csv_data,
        file_name="sequence_analysis.csv",
        mime="text/csv"
    )

    report = "FASTA SEQUENCE ANALYSIS REPORT\n"
    report += "================================\n\n"

    for sequence_id, seq in sequences.items():

        comp = calculate_composition(seq)

        report += f"Sequence ID: {sequence_id}\n"
        report += f"Length: {len(seq)}\n"
        report += f"A: {comp['A']}\n"
        report += f"T: {comp['T']}\n"
        report += f"G: {comp['G']}\n"
        report += f"C: {comp['C']}\n"
        report += f"GC%: {calculate_gc(seq):.2f}\n"
        report += f"AT%: {calculate_at(seq):.2f}\n\n"

    st.download_button(
        label="Download Text Report",
        data=report,
        file_name="sequence_analysis_report.txt",
        mime="text/plain"
    )


else:

    # ==========================================
    # 15. INITIAL SCREEN
    # ==========================================

    st.info("Upload a FASTA file using the sidebar to begin.")

    st.subheader("About this application")

    st.write(
        """
        This application analyses DNA sequences using Python
        and bioinformatics libraries.

        It supports multiple FASTA sequences and provides:

        - DNA sequence validation
        - Sequence length and nucleotide composition
        - GC and AT percentage calculation
        - Complement and reverse complement
        - DNA transcription and protein translation
        - Start and stop codon identification
        - Motif searching
        - Sequence comparison
        - Data visualization
        - CSV and text report downloads
        """
    )

