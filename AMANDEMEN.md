# AMANDEMEN

## A1 (2026-12-25, setelah melihat hasil internal, SEBELUM data eksternal dibuka)
**Masalah.** Matriks GSE41177 di GEO tidak setara antar-kelompok: median ekspresi irama sinus 6,57 dan AF 7,83; 99,4% gen tampak naik pada AF dan 13.847 dari 15.636 gen "signifikan". Hasil internal pertama (28 gen, 26 naik) terdorong artefak ini dan dibatalkan (arsip: hasil/v1_batal). Satu array irama sinus (GSM1005420) berkorelasi hanya sekitar 0,70 dengan array lain.
**Perubahan.** (1) Normalisasi kuantil di dalam tiap dataset, pada semua gen terpilih, tanpa label. (2) Aturan mutu tanpa label: array dengan median korelasi Spearman < 0,90 terhadap array lain di datasetnya dibuang. Keduanya berlaku sama untuk keempat dataset.
**Tidak berubah.** Hipotesis, definisi gen inti, ukuran utama eksternal, kriteria berhasil.
**Konsekuensi.** Angka pilot (45 gen inti, 5 gen terbitan) juga memakai matriks tak ternormalisasi dan pasien ganda, jadi tidak boleh dikutip sebagai temuan.

## A2 (2026-12-25, SEBELUM skor eksternal dihitung; hanya nama kolom yang sudah dilihat)
Aturan normalisasi kuantil dari A1 juga dipakai pada kohort eksternal (setelah log2 CPM untuk RNA-seq). Gen RNA-seq disaring tanpa label: CPM >= 1 pada >= separuh sampel. Aturan mutu korelasi 0,90 hanya untuk microarray; pada RNA-seq korelasi dilaporkan saja. ID Ensembl GSE269882 dipetakan ke simbol lewat mygene.info. E2 memakai berkas human_merged_genebody_exp karena berkas gene_name tidak memuat sampel AF.

## A3 (dicatat saat penulisan, setelah hasil eksternal terlihat; tidak mengubah uji utama)
Penyederhanaan pelaksanaan dari protokol: (a) LODO memilih 134 gen ber-|z| terbesar yang searah di 3 dataset latih, tanpa permutasi ulang; (b) daya dihitung pada alfa tetap 0,001 dua sisi sebagai pendekatan FDR 0,05; (c) latar literatur dipadankan dengan 200 gen ber-|z| acuan terdekat; (d) analisis dampak kesalahan data (skrip 09) ditambahkan dan bersifat eksploratif; (e) aturan ">20 gen per artikel" tidak pernah terpakai; (f) cek GWAS/Open Targets (opsional) tidak dikerjakan. Uji kompetitif GSE128188 kanan menghasilkan sebagian nilai acak kosong, jadi p kompetitifnya tidak dilaporkan.

## A4 (2026-12-25, SETELAH uji eksternal utama diketahui gagal, SEBELUM GSE282504 dan GSE219054 diunduh; baru metadata GEO yang dilihat)
**Kedudukan.** Uji tambahan. Hasil uji utama (4 kohort) tidak berubah dan tetap dilaporkan sebagai tidak memenuhi kriteria, apa pun hasil uji ini. Daftar gen, arah, dan rumus skor beku (hash hasil/hash_gen_beku.txt).
**Data.** E5 GSE282504, atrium kiri, 20 AF / 10 kontrol. E6 GSE219054, apendiks kiri: 16 pustaka berasal dari 8 pasien (AF1, 4, 5, 6; SR1, 2, 3, 6), jadi 4 AF / 4 SR; dipakai hanya pustaka "Homo" (RNA panjang), satu per pasien. Pustaka "Human" (berkas 18-36 KB) tidak dipakai.
**Pra-proses.** Hitungan mentah: sama dengan A2. Bila hanya ada FPKM/TPM: log2(x+1), gen disaring bila >= 1 pada >= separuh sampel, lalu normalisasi kuantil. Bila hitungan dan FPKM ada, hitungan yang dipakai. Kohort dikeluarkan bila berkas memuat < 10.000 gen tersaring atau < 80% gen inti. Tidak ada sampel yang dibuang karena skornya.
**Ukuran utama uji tambahan.** Hedges g skor, gabungan efek acak E5+E6. Terpenuhi bila batas bawah IK95 > 0. Bila satu kohort dikeluarkan, dipakai kohort yang tersisa.
**Sekunder.** Tiap kohort (g, AUC, permutasi, kompetitif, proporsi searah); gabungan 6 kohort dan gabungan 4 kohort atrium kiri, keduanya deskriptif dan ditandai post hoc.
**Integritas, dilaporkan apa pun hasilnya.** Persen gen lebih tinggi pada AF sebelum normalisasi kuantil, korelasi antar-sampel, pasangan sampel dengan korelasi > 0,995, dan jenis kelamin dari RPS4Y1/XIST per kelompok.
**Satu kali jalan.** Skrip 14 di-hash sebelum unduhan; bila hanya pembacaan format berkas yang harus diubah, perubahannya dicatat di sini.

**Catatan pembacaan A4 (sebelum skor dihitung).** GSE282504 = hitungan mentah per ENSG, dipetakan lewat mygene.info seperti A2; xlsx diubah ke TSV (skrip 14a), peta ID di 14b, pembaca di baca14.py. GSE219054 "Homo" = hitungan lncRNA per transkrip; tidak satu pun dari 134 gen inti terukur, sehingga dikeluarkan menurut aturan cakupan 80%. "Human" = miRNA. Skrip 14 tidak diubah sejak di-hash.

## A5 (2026-12-25, setelah semua hasil terlihat; sebelum berkas CEL dibuka)
**Tujuan.** Menguji dugaan 4 pasien ganda dari data mentah terbuka, tanpa menghubungi pembuat data. Tidak mengubah gen inti, skor, atau uji eksternal, apa pun hasilnya.
**Cara.** (1) Kesamaan berkas/array: hash intensitas dan tanggal pindai dari tajuk CEL. (2) Sidik jari probe: log2 PM ternormalisasi kuantil dikurangi median probeset-nya (menghilangkan sebagian besar ekspresi; varian urutan menggeser probe tunggal). Probe dipilih hanya dari kesesuaian dua lokasi dalam orang yang sama di tiap seri, tanpa melihat pasangan antar-seri. (3) Dinyatakan didukung bila keempat pasangan adalah pasangan terbaik timbal balik dan korelasinya di atas semua pasangan antar-orang lain.

**Hasil A5 dan tambahan post hoc.** Keempat pasangan didukung di semua ambang; dua di antaranya memakai nomor pasien laboratorium yang sama di nama berkas CEL (76 dan 19). Tidak ada array yang identik: RNA pasien yang sama dihibridisasi ulang. Saat membaca tajuk ditemukan tanggal pindai AF dan irama sinus terpisah total di GSE41177 dan GSE79768; skrip 18 dan 19 (dampak batch) ditambahkan setelah temuan ini dan bersifat eksploratif. Gen inti dan uji eksternal tidak diubah.
