# Replay guide

Building a PDF does not formalize its proof. Run programs with assertions enabled (no python -O or compiler -DNDEBUG). Python scripts that import SymPy require Python 3.10+ and SymPy. Use C++17 for the C++ verifiers, and install GNU MP headers and libraries for the low-degree search.

## #677: length eight
From directory 677:
~~~
python -B verify_677_eight_reciprocity.py
python -B verify_677_eight_reciprocity_sieve.py
python -B verify_677_eight_height.py 1200
~~~
The first command replays the two all-height exclusions. The second checks the necessary residue sieve for all ratios and accepts optional separate ratios such as 35/3 and 7/5. The third checks the independent finite-height certificate. The latter two can take several minutes.

## #677: perfect-power ratios, alignment, spacing
~~~
g++ -std=c++17 -O3 verify_677_low_degree.cpp -lgmpxx -lgmp -o low677
./low677 7
./low677 100
python -B verify_677_degree7_audit.py
g++ -std=c++17 -O3 verify_677_alignment.cpp -o alignment677
./alignment677
python -B verify_677_gap.py
python -B verify_677_seven_postcomposition.py
~~~
The H=100 invocation checks all 22,147 classes. This and the alignment search are longer checks. The companion Runge proof supplies each height ceiling. The gap and postcomposition scripts verify finite algebraic components of the proofs.

## #404: fixed-prime row certificates
From directory 404:
~~~
for f in verify_404_spare verify_404_two_rows verify_404_three_rows verify_404_spare_top13 verify_404_nine_twice; do
  g++ -std=c++17 -O3 "$f.cpp" -o "$f" && "./$f" || exit
done
python -B verify_404_fair.py
~~~
The bridge proof explains which row certificate supplies each valuation jump. Finite support certificates and analytic estimates have separate verification scopes.

## PDFs and sources
Prebuilt proof PDFs are included for the squarefree sums, partition primes, and #949. The LaTeX sources are next to the PDFs. Markdown files are the full proof or technical working notes; file-level caveats carry through. The report TeX is in source/.

To check package integrity from the extracted directory:
~~~
sha256sum -c SHA256SUMS
~~~
