# PROTOKOL Topik 3: replikasi gen atrial fibrilasi (AF) antar-dataset

Status: dibekukan sebelum analisis konfirmasi dan sebelum data eksternal dibuka. Bukan praregistrasi OSF. Pilot (LAPORAN.md) sudah melihat keempat dataset internal, jadi hasil internal bersifat eksploratif; hanya uji eksternal yang konfirmatori.

## Hipotesis
- H1 (internal): metaanalisis menemukan gen yang berubah konsisten pada AF di atrium kiri melebihi yang diharapkan pada label acak.
- H2 (literatur): gen terbitan jarang tereplikasi di dataset yang TIDAK dipakai artikel asalnya.
- H3 (eksternal, utama): satu skor dari gen inti lebih tinggi pada AF di kohort independen.

## Data
Internal (atrium kiri, GPL570): GSE41177, GSE79768, GSE115574, GSE14975. Hanya sampel atrium kiri/apendiks kiri, satu sampel per pasien.
**Pasien ganda:** GSE41177 dan GSE79768 memuat 4 pasien yang sama (3 AF: P47, P32, L43; 1 SR: P62), dideteksi dengan sidik jari probe autosom yang dipilih di GSE115574 tanpa label (skrip 01). Tiap pasien dipakai sekali, disimpan di dataset tempat kelompoknya lebih langka: 3 AF dibuang dari GSE41177, 1 SR dibuang dari GSE79768. Jumlah akhir AF/SR: 13/3, 7/5, 14/15, 5/5 = 39/28.
Eksternal terkunci:
- E1 GSE128188 apendiks kiri, 5 AF / 5 SR, RNA-seq
- E2 GSE138252 inti kardiomiosit atrium kiri; AF GSM4103441-45, kontrol LA GSM4103430, 37, 38, 39, 40 (5/5). Sampel tambahan GSM4775xxx tidak dipakai (batch lain, tanpa AF)
- E3 GSE269882 apendiks kanan; AF = persisten + paroksismal (10), SR (9). AF pascaoperasi (8) dianalisis terpisah, bukan AF saat sampel diambil
- E4 GSE2240 (GPL96) apendiks kanan, 10 AF permanen / 20 SR, microarray. Berkas sudah ada di data/, kontras AF belum pernah dihitung
Dikeluarkan dari metadata saja: GSE226283 (semua AF), GSE127856 (tanpa kontras AF), GSE226282 (2/2, label judul dan karakteristik bertentangan).

## Pra-proses
Satu probe per gen: probe dengan rata-rata peringkat ekspresi tertinggi di keempat dataset (tanpa label); 25% terendah dibuang. Hasil 15.636 gen. RNA-seq: CPM log2(x+1) dari hitungan (atau log2(TPM/FPKM+1) bila hanya itu yang ada). E1-E4: duplikat simbol diambil yang rata-ratanya tertinggi.

## Analisis utama internal
Hedges g per gen dengan varians termoderasi (eBayes), digabung efek acak DerSimonian-Laird. Nilai p dari z gabungan terhadap null permutasi label dalam tiap dataset (1.000 permutasi, digabung antar-gen), FDR Benjamini-Hochberg.
**Gen inti = FDR < 0,05 DAN arah sama di 4 dataset.** Bila < 10 gen, dipakai 50 gen dengan |z| terbesar yang searah di 4 dataset. Bila > 200 gen, skor memakai 200 dengan |z| terbesar.
Jumlah gen inti diuji terhadap jumlah pada label acak (p permutasi).
Sekunder: aturan pilot (AUC > 0,7 atau < 0,3 searah di 4 dari 4); I2; leave-one-dataset-out (LODO): gen inti dipilih ulang dari 3 dataset, skor diuji di dataset keempat.

## Literatur
Semua artikel Europe PMC yang memakai >= 1 dari 4 dataset dengan AF di judul/abstrak. Gen yang diklaim sebagai hasil utama (hub, diagnostik, kunci) diambil dari judul/abstrak, dibaca satu per satu; teks penuh dipakai untuk menentukan dataset yang dipakai. Penyaring angka: 1-20 gen per artikel.
**Ukuran utama H2:** untuk tiap pasangan artikel-gen, uji di dataset internal yang tidak disebut artikel itu. Arah acuan = tanda efek di dataset yang dipakai artikel. Tereplikasi = meta dataset-tak-terpakai searah dan p satu sisi < 0,05. Pembanding: semua gen, dengan ambang arah acuan yang sama. IK95 dari bootstrap klaster per gen (2.000).
Sekunder: proporsi gen terbitan unik yang masuk gen inti dan searah 4/4; jumlah artikel yang menggabung GSE41177 dan GSE79768 seolah independen.

## Uji eksternal (satu kali)
Skor = rata-rata z gen naik dikurangi gen turun; z dihitung di dalam kohort tanpa label.
**Ukuran utama H3:** Hedges g skor AF vs SR, digabung efek acak dari E1-E4 (IK95 normal). Berhasil bila g > 0 dan batas bawah IK95 > 0.
Sekunder: tiap kohort (g, AUC dengan IK95 bootstrap 2.000, p permutasi label); kiri saja (E1+E2); E1 atrium kanan berpasangan; AF pascaoperasi di E3; uji kompetitif terhadap 2.000 set gen acak berukuran sama yang dipadankan ekspresinya; proporsi gen inti searah di tiap kohort.
Daya, dihitung sebelum membuka: SE gabungan (efek tetap) kira-kira 0,25, jadi daya 80% untuk g >= 0,7. E1 saja hanya kuat untuk g >= 1,8.

## Ketahanan
Tanpa membuang pasien ganda; koreksi seks (dari RPS4Y1/XIST); koreksi skor makrofag (CD68, CD163, C1QA, C1QB, CSF1R, MRC1; gen inti yang ada di daftar ini tidak dipakai di skor makrofag) dan fibroblas (COL1A1, COL1A2, DCN, LUM, PDGFRA); g tak termoderasi; pengecualian GSE14975; GSE115574 saja (kedua kelompok regurgitasi mitral berat).

## Analisis daya
Dari sebaran efek meta: ukuran sampel per kelompok agar satu dataset mendeteksi separuh gen inti pada FDR 0,05, dan peluang menemukan ulang gen inti pada n = 5, 10, 15, 20, 30, 50, 100. Efek dikoreksi winner's curse memakai estimasi LODO.
