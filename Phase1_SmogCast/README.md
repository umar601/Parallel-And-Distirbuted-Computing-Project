# SmogCast CCP-1, Phase 1 (CC425 PDC, Fall 2026)

Group: [Group name]

## Files

| File | Content |
|---|---|
| 01_Problem_Analysis.pdf | Stakeholders, conflicts, acceptance criteria, assumptions |
| 02_Decomposition_Design.pdf | Dependences, halo, Foster's steps, OpenMP/MPI/CUDA plans |
| 03_Serial_Baseline/serial.cpp | The verified serial program (one file) |
| 03_Serial_Baseline/make_data.py | Runs the instructor's generator to make the input data |
| 03_Serial_Baseline/generate_smogcast_dataset.py | Instructor's generator, unmodified |
| 03_Serial_Baseline/output/ | Sample output of our runs |
| 04_Baseline_Performance.pdf | Timing, profile, performance model, Amdahl bound |
| Contribution_Log.pdf | Who did what |
| editable_word/ | Word versions of the reports |

## Requirements

- A C++ compiler: g++ (C++11 or newer)
- Python 3

Tested on the team laptop: Intel Core i7-12700H, 32 GB RAM, Windows 11 Home 25H2, MinGW.org GCC 6.3.0-1, Visual Studio Code with the PowerShell terminal. The same three hashes were also obtained with g++ 13.3 on 64-bit Linux.

## Build and run (VS Code terminal, inside the 03_Serial_Baseline folder)

```
python make_data.py M
g++ -std=c++17 -O3 -msse2 -mfpmath=sse -ffp-contract=off serial.cpp -o serial
serial test
serial ref64
serial S reps=5
serial M reps=5
serial S members=16 reps=5
```

On Windows PowerShell, write `.\serial.exe` instead of `serial`. On Linux or macOS, write `./serial`.

`-msse2 -mfpmath=sse` makes 32-bit compilers use standard 64-bit (SSE2) arithmetic instead of the old 80-bit x87 unit. Without it, an old 32-bit MinGW gave a different hash. `-ffp-contract=off` keeps the result the same at every optimisation level. The code also compiles with older compilers (`-std=c++11` works too). On Linux, `-march=native` can be added for speed; on Windows leave it out, because some MinGW versions crash with it.

- `python make_data.py` without `M` makes only the 64 x 64 and S data (fast). With `M` it also makes the 480 x 480 data (about 450 MB).
- `serial test` runs verification tests T1 to T10 and must end with `ALL TESTS PASSED`.
- `reps=5` does one untimed warm-up and then 5 timed runs, and prints the minimum and mean of each phase.
- Our own laptop runs are saved in `output/run_output.txt`.
- Outputs go to `output/<tier>/`: hourly_summary.csv, district_stats.csv, hotspots.csv, final_field_member0.csv, exceedance_probability.csv.

## Expected final-field hashes

| Run | Steps | Hash |
|---|---|---|
| serial ref64 | 672 | bba5217dbfb5f002 |
| serial S | 1,200 | 13e96e47122a63fe |
| serial M | 5,232 | fac65c7b387e8518 |

The same hash means a bit-identical result. `-ffp-contract=off` keeps the result the same at every optimisation level.

## Assumptions

Values not given by the client are named constants at the top of serial.cpp, tagged [ASSUMED], and are explained in 01_Problem_Analysis.pdf, section 5.

## AI-assistance disclosure

[Edit before submitting.] Claude (Anthropic) was used to explain the brief, draft serial.cpp and draft the reports. The team ran, checked and is able to explain all of it.
