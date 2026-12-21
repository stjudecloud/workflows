FROM hkubal/clair3:v2.0.6

# Illumina full-alignment fix. Upstream realigner.cpp declares `free_memory` as
# `static` inside its `extern "C"` block, so the realigner library doesn't export
# it. RealignReads.py calls it after every realignment, so each full-alignment
# chunk dies with "No symbol free_memory found in library", while run_clair3.sh
# still exits 0 and the merged VCF loses about half its calls. Drop `static` and
# rebuild the library with the upstream build command, then check the symbol is
# present. Only `--platform ilmn` uses the realigner.
RUN cd /opt/bin/preprocess/realign \
    && sed -i 's/static void free_memory(/void free_memory(/' realigner.cpp \
    && grep -q ' void free_memory(' realigner.cpp \
    && g++ -std=c++14 -O1 -shared -fPIC -o realigner ssw_cpp.cpp ssw.c realigner.cpp \
    && grep -a -q free_memory realigner
