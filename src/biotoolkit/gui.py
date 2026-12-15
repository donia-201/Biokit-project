"""Optional Tkinter GUI exposing the Lab 1 functions."""
from __future__ import annotations
import tkinter as tk
from tkinter import ttk, messagebox
import threading
import queue
import time
from statistics import median
from tkinter import filedialog
from . import lab1_dna as dna
from .lab5_motif_score import brute_force_motif, brute_force_motif_parallel
def main() -> None:
    root = tk.Tk()
    root.title("BioKit")
    root.geometry("820x680")
    ttk.Label(root, text="BioKit", font=("Arial", 17, "bold")).pack(anchor="w", padx=16, pady=12)
    tabs = ttk.Notebook(root); tabs.pack(fill="both", expand=True, padx=12, pady=8)

    seq_tab = ttk.Frame(tabs, padding=12); tabs.add(seq_tab, text="DNA Analysis")
    ttk.Label(seq_tab, text="DNA sequence (A, C, G, T; lowercase accepted)").pack(anchor="w")
    seq_box = tk.Text(seq_tab, height=5, wrap="word"); seq_box.pack(fill="x", pady=6)
    row = ttk.Frame(seq_tab); row.pack(fill="x", pady=4)
    ttk.Label(row, text="GC window size:").pack(side="left")
    window_var = tk.StringVar(value="20"); ttk.Entry(row, textvariable=window_var, width=8).pack(side="left", padx=6)
    result_box = tk.Text(seq_tab, height=13, wrap="word", state="disabled"); result_box.pack(fill="both", expand=True, pady=8)
    def analyze():
        raw = "".join(seq_box.get("1.0", "end").split())
        try:
            w = int(window_var.get())
            lines = [f"Length: {len(raw)}", f"Complement: {dna.complement(raw)}", f"Reverse complement: {dna.reverse_complement(raw)}", f"GC content: {dna.gc_content(raw):.6f}", f"Hydrogen bonds: {dna.hydrogen_bonds(raw)}"]
            if raw and 1 <= w <= len(raw): lines.append(f"Most GC-rich window (0-based): {dna.most_gc_rich_window(raw, w)}")
            elif w <= 0: raise ValueError("Window size must be positive")
            result_box.configure(state="normal"); result_box.delete("1.0", "end"); result_box.insert("end", "\n".join(lines)); result_box.configure(state="disabled")
        except Exception as exc: messagebox.showerror("Input error", str(exc))
    ttk.Button(seq_tab, text="Analyze DNA", command=analyze).pack(anchor="w")
    site_row = ttk.Frame(seq_tab); site_row.pack(fill="x", pady=8)
    ttk.Label(site_row, text="Restriction site:").pack(side="left")
    site_var = tk.StringVar(); ttk.Entry(site_row, textvariable=site_var, width=14).pack(side="left", padx=6)
    def search_site():
        try:
            raw = "".join(seq_box.get("1.0", "end").split())
            messagebox.showinfo("Restriction site", f"1-based positions: {dna.find_sites(raw, site_var.get())}\nPalindromic: {dna.is_palindromic_site(site_var.get())}")
        except Exception as exc: messagebox.showerror("Input error", str(exc))
    ttk.Button(site_row, text="Find sites + palindrome", command=search_site).pack(side="left")

    fasta_tab = ttk.Frame(tabs, padding=12); tabs.add(fasta_tab, text="FASTA Parser")
    ttk.Label(fasta_tab, text="Paste FASTA text").pack(anchor="w")
    fasta_box = tk.Text(fasta_tab, height=12, wrap="word"); fasta_box.pack(fill="both", expand=True, pady=6)
    fasta_result = tk.Text(fasta_tab, height=10, wrap="word", state="disabled"); fasta_result.pack(fill="both", expand=True, pady=6)
    def parse_records():
        try:
            records = dna.parse_fasta(fasta_box.get("1.0", "end"))
            lines = [f"Records: {len(records)}"]
            for name, sequence in records.items(): lines.append(f"{name}: length={len(sequence)}, GC={dna.gc_content(sequence):.3f}, H-bonds={dna.hydrogen_bonds(sequence)}")
            fasta_result.configure(state="normal"); fasta_result.delete("1.0", "end"); fasta_result.insert("end", "\n".join(lines)); fasta_result.configure(state="disabled")
        except Exception as exc: messagebox.showerror("FASTA error", str(exc))
    ttk.Button(fasta_tab, text="Parse FASTA", command=parse_records).pack(anchor="w")

    storage_tab = ttk.Frame(tabs, padding=12); tabs.add(storage_tab, text="Storage Calculator")
    bases_var = tk.StringVar(value="3100000000"); bits_var = tk.StringVar(value="2")
    ttk.Label(storage_tab, text="Number of bases").pack(anchor="w", pady=(8,2)); ttk.Entry(storage_tab, textvariable=bases_var).pack(anchor="w")
    ttk.Label(storage_tab, text="Bits per base").pack(anchor="w", pady=(8,2)); ttk.Entry(storage_tab, textvariable=bits_var).pack(anchor="w")
    storage_result = ttk.Label(storage_tab, text="", font=("Arial", 13, "bold")); storage_result.pack(anchor="w", pady=12)
    def calculate_storage():
        try: storage_result.config(text=f"Estimated storage: {dna.storage_mb(int(bases_var.get()), int(bits_var.get())):.3f} MB")
        except Exception as exc: messagebox.showerror("Input error", str(exc))
    ttk.Button(storage_tab, text="Calculate", command=calculate_storage).pack(anchor="w")
    motif_tab = ttk.Frame(tabs, padding=12)
    tabs.add(motif_tab, text="Motif Analysis")
    ttk.Label( motif_tab,   text="Enter DNA sequences (one sequence per line):" ).pack(anchor="w")
    motif_box = tk.Text(motif_tab, height=8, wrap="word")
    motif_box.pack(fill="x", pady=6)
    ttk.Label(motif_tab, text="Motif length:").pack(anchor="w")
    motif_length_var = tk.StringVar(value="3")
    ttk.Entry( motif_tab, textvariable=motif_length_var, width=10).pack(anchor="w", pady=4)

    ttk.Label(motif_tab, text="Number of processes:").pack(anchor="w")
    jobs_var = tk.StringVar(value="2")
    ttk.Entry( motif_tab, textvariable=jobs_var, width=10 ).pack(anchor="w", pady=4)
    motif_result = tk.Text( motif_tab, height=8, wrap="word", state="disabled" )
    motif_result.pack(fill="both", expand=True, pady=8)

    def analyze_motifs():
        try:
            sequences = [  line.strip().upper() for line in motif_box.get("1.0", "end").splitlines()  if line.strip()]

            motif_length = int(motif_length_var.get())
            jobs = int(jobs_var.get())

            # Validate input
            if not sequences:
                raise ValueError("Enter at least one DNA sequence.")

            if motif_length <= 0:
                raise ValueError("Motif length must be positive.")

            if jobs <= 0:
                raise ValueError("Number of processes must be positive.")

            positions, result_score = brute_force_motif_parallel( sequences, motif_length, jobs  )

            output = (
                f"Best motif positions: {positions}\n"
                f"Best motif score: {result_score}\n"
                f"Processes used: {jobs}" )

            motif_result.configure(state="normal")
            motif_result.delete("1.0", "end")
            motif_result.insert("end", output)
            motif_result.configure(state="disabled")

        except Exception as exc:
            messagebox.showerror("Motif Analysis Error", str(exc))

    ttk.Button( motif_tab, text="Run Parallel Motif Search", command=analyze_motifs ).pack(anchor="w")


    # =========================================================
    # BENCHMARK RESULTS TAB
    # =========================================================

    benchmark_tab = ttk.Frame(tabs, padding=12)
    tabs.add(benchmark_tab, text="Benchmark Results")

    ttk.Label(
        benchmark_tab,
        text="Lab 5 - Serial vs Parallel Benchmark",
        font=("Arial", 14, "bold")
    ).pack(anchor="w", pady=8)

    # Selected FASTA file.
    benchmark_file = tk.StringVar(value="No file selected")

    ttk.Label(
        benchmark_tab,
        textvariable=benchmark_file
    ).pack(anchor="w", pady=5)

    # Motif length.
    ttk.Label(benchmark_tab, text="Motif length:").pack(anchor="w")

    benchmark_length = tk.StringVar(value="5")

    ttk.Entry(
        benchmark_tab,
        textvariable=benchmark_length,
        width=10
    ).pack(anchor="w", pady=5)

    # Status.
    benchmark_status = ttk.Label(
        benchmark_tab,
        text="Select a FASTA file to begin."
    )
    benchmark_status.pack(anchor="w", pady=5)

    # Results table.
    columns = ("workers", "time", "speedup", "correct")

    benchmark_table = ttk.Treeview(
        benchmark_tab,
        columns=columns,
        show="headings",
        height=8
    )

    benchmark_table.heading("workers", text="Workers")
    benchmark_table.heading("time", text="Time (seconds)")
    benchmark_table.heading("speedup", text="Speedup")
    benchmark_table.heading("correct", text="Correct")

    benchmark_table.column("workers", width=100, anchor="center")
    benchmark_table.column("time", width=150, anchor="center")
    benchmark_table.column("speedup", width=120, anchor="center")
    benchmark_table.column("correct", width=100, anchor="center")

    benchmark_table.pack(fill="x", pady=10)

    # Store selected sequences.
    selected_sequences = []

    # Queue for communication with the background thread.
    benchmark_queue = queue.Queue()

    # ---------------------------------------------------------
    # SELECT FASTA FILE
    # ---------------------------------------------------------

    def select_benchmark_fasta():

        file_path = filedialog.askopenfilename(
            title="Select FASTA file",
            filetypes=[
                ("FASTA files", "*.fasta *.fa"),
                ("All files", "*.*")
            ]
        )

        if not file_path:
            return

        try:
            # Read the FASTA file using Lab 1.
            with open(file_path, "r", encoding="utf-8") as file:
             fasta_text = file.read()
             records = dna.parse_fasta(fasta_text)
            # Extract sequences from the dictionary.
            sequences = [
                sequence.strip().upper()
                for sequence in records.values()
                if sequence.strip()
            ]

            if not sequences:
                raise ValueError("No DNA sequences found.")

            # Validate DNA input.
            if any(set(s) - set("ACGT") for s in sequences):
                raise ValueError(
                    "This benchmark requires sequences containing "
                    "only A, C, G and T."
                )

            selected_sequences.clear()
            selected_sequences.extend(sequences)

            benchmark_file.set(
                "Selected: " + file_path.split("/")[-1].split("\\")[-1]
            )

            benchmark_status.config(
                text=f"Loaded {len(sequences)} DNA sequences."
            )

        except Exception as exc:
            messagebox.showerror("FASTA Error", str(exc))

    ttk.Button(
        benchmark_tab,
        text="Select FASTA File",
        command=select_benchmark_fasta
    ).pack(anchor="w", pady=5)

    # ---------------------------------------------------------
    # RUN BENCHMARK
    # ---------------------------------------------------------

    def run_gui_benchmark():

        if not selected_sequences:
            messagebox.showwarning(
                "Missing input",
                "Select a FASTA file first."
            )
            return

        try:
            motif_length = int(benchmark_length.get())

            if motif_length <= 0:
                raise ValueError("Motif length must be positive.")

            if any(len(s) < motif_length for s in selected_sequences):
                raise ValueError(
                    "Motif length exceeds the shortest sequence."
                )

        except ValueError as exc:
            messagebox.showerror("Input Error", str(exc))
            return

        # Copy input for this benchmark.
        sequences = list(selected_sequences)

        # Benchmark settings.
        repeats = 3
        worker_counts = [1, 2, 4, 8]

        # Clear previous results.
        for item in benchmark_table.get_children():
            benchmark_table.delete(item)

        benchmark_status.config(text="Benchmark running...")
        run_benchmark_button.config(state="disabled")

        def benchmark_worker():

            try:
                # First calculate the serial result and time.
                serial_times = []

                for _ in range(repeats):

                    start = time.perf_counter()

                    serial_result = brute_force_motif(
                        sequences,
                        motif_length
                    )

                    serial_times.append(
                        time.perf_counter() - start
                    )

                serial_time = median(serial_times)

                # Test different numbers of workers.
                for workers in worker_counts:

                    parallel_times = []
                    parallel_result = None

                    for _ in range(repeats):

                        start = time.perf_counter()

                        parallel_result = brute_force_motif_parallel(
                            sequences,
                            motif_length,
                            workers
                        )

                        parallel_times.append(
                            time.perf_counter() - start
                        )

                    parallel_time = median(parallel_times)

                    # Check if both algorithms return the same result.
                    correct = parallel_result == serial_result

                    # Calculate speedup.
                    speedup = (
                        serial_time / parallel_time
                        if parallel_time > 0 else 0
                    )

                    benchmark_queue.put((
                        workers,
                        parallel_time,
                        speedup,
                        correct
                    ))

                benchmark_queue.put(("DONE",))

            except Exception as exc:
                benchmark_queue.put(("ERROR", str(exc)))

        threading.Thread(
            target=benchmark_worker,
            daemon=True
        ).start()

        check_benchmark_results()

    # ---------------------------------------------------------
    # DISPLAY BENCHMARK RESULTS
    # ---------------------------------------------------------

    def check_benchmark_results():

        try:
            while True:

                result = benchmark_queue.get_nowait()

                if result[0] == "DONE":

                    benchmark_status.config(
                        text="Benchmark completed!"
                    )

                    run_benchmark_button.config(state="normal")
                    return

                if result[0] == "ERROR":

                    messagebox.showerror(
                        "Benchmark Error",
                        result[1]
                    )

                    benchmark_status.config(
                        text="Benchmark failed."
                    )

                    run_benchmark_button.config(state="normal")
                    return

                workers, elapsed, speedup, correct = result

                benchmark_table.insert(
                    "",
                    "end",
                    values=(
                        workers,
                        f"{elapsed:.4f}",
                        f"{speedup:.3f}x",
                        "Yes" if correct else "No"
                    )
                )

        except queue.Empty:
            pass

        root.after(100, check_benchmark_results)

    run_benchmark_button = ttk.Button(
        benchmark_tab,
        text="Run Benchmark",
        command=run_gui_benchmark
    )

    run_benchmark_button.pack(anchor="w", pady=10)


    root.mainloop()

if __name__ == "__main__": main()
