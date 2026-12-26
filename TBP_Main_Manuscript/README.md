# The Connecting Thread Theory

**Naskah utama hasil revisi P1–P5 · Cefiyana**

Buka `The_Connecting_Thread_Theory.pdf` untuk membaca naskah 38 halaman. Sumber yang bisa disunting berada di `The_Connecting_Thread_Theory.tex`. Keduanya menggunakan bahasa Inggris dan mempertahankan susunan dua kolom, sepuluh bagian serta judul naskah utama. Catatan untuk penulis tersedia dalam bahasa Indonesia di `notes/Integrasi_P1_P5.md`.

## Membaca hasil

- Halaman 1–4 memaparkan alasan TBP dibangun serta bagaimana empat label, enam pasangan, dua batas, dan satu bulk digunakan.
- Halaman 8–16 menghubungkan aksi, spektrum, penahanan energi, muatan internal, dan gelombang balik. Persamaan S16 memberikan uji transfer dan S17 mengikat energi dengan waktu tempuh.
- Halaman 16–24 membahas konstanta interaksi, aturan energi materi, gravitasi, dan kosmologi. Tabel 1 di halaman 26 memisahkan aturan, keluaran, dan pembanding empiris.
- Halaman 24–34 menguji implikasi kuantitatif. Figur 6 di halaman 35 mempertemukan prediksi dari frekuensi dengan hasil pulsa dan perhitungan kisi. Bagian IX menguraikan cara menguji hubungan tersebut.
- `notes/contents.csv` dan `notes/labels.csv` memetakan halaman, judul, serta label LaTeX. Nomor 1–85, 17a–17e, dan 85a–85d tetap. Hasil tambahan memakai S1–S17.

## Menyunting dan membangun PDF utama

Jalankan dari direktori yang memuat berkas utama. Pertahankan folder `figures/` di samping sumber. Gunakan pdfLaTeX dengan TeX Live yang menyediakan Latin Modern, AMS, mathtools, bm, graphicx, geometry, booktabs, array, enumitem, cite, xcolor, tabularx, microtype, needspace dan hyperref. Pustaka sudah ada di berkas utama. Kompilasi ini tidak memakai Python, BibTeX ataupun data daring.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode The_Connecting_Thread_Theory.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode The_Connecting_Thread_Theory.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode The_Connecting_Thread_Theory.tex
```

Pada Overleaf, jadikan `The_Connecting_Thread_Theory.tex` dokumen utama dan pilih pdfLaTeX. Cukup unggah berkas tersebut dan enam PDF dalam `figures/` dengan struktur folder yang sama. Untuk penyuntingan panjang, periksa kembali pemisah kolom sebelum entri `boundary` di daftar pustaka. Pemisah itu menyeimbangkan kolom referensi edisi ini. PDF figur sudah tersedia sehingga peringatan epstopdf tentang shell escape tidak memengaruhi hasil.

## Arsip pembuktian dan data

| Lokasi | Isi |
|---|---|
| `figures/` | Figur 1–6 secara terpisah dalam PDF dan PNG 600 dpi. Naskah memakai PDF. |
| `data/P1/` hingga `data/P5/` | Sumber LaTeX catatan penelitian asli, register yang relevan, dan seluruh berkas hasil per tahap. Sumber pendukung ini memakai XeLaTeX dengan font yang tertera pada setiap preambel. |
| `data/P5/results/comparison111.csv` | Perbandingan baseline, V2.2 dan P1–P5. Ada 111 baris historis dengan 39 pembanding. Sel kosong untuk identitas partikel berarti belum ada penetapan. |
| `data/P5/results/link.csv` dan `poles.csv` | Data Figur 6. |
| `data/protected.csv` | Sidik digital 15 berkas yang terkait tujuh studi fenomenologi. Naskah dan skrip fenomenologi serta arsip B41 tetap di arsip induk. |
| `notes/` | Peta integrasi, sumber, nomor persamaan, laporan kompilasi dan verifikasi. |
| `verification/` | Pemeriksaan paket, dua skrip figur, dan perhitungan ulang dinamika serta uji transfer P5. |

## Pemeriksaan

Jalankan langkah pertama sebelum mengubah atau mengompilasi berkas. Gunakan salinan kerja bila ingin menyimpan distribusi persis seperti saat diterima.

```sh
python -B verification/check.py
```

Skrip di atas hanya memakai pustaka standar Python. Skrip memeriksa SHA-256, hubungan sumber, konsistensi penomoran dan beberapa persamaan serta tabel. Integritas studi dilaporkan berdasarkan pengecekan terhadap arsip induk saat pengemasan. Pengecekan lokal mencakup register yang disertakan.

Untuk menjalankan ulang komputasi gunakan lingkungan Python 3.12 dengan versi paket yang disertakan. Pasang dependensi pada lingkungan terpisah bila diperlukan.

```sh
python -m pip install -r verification/requirements.txt
python -B verification/TBP_Legacy_Restored.py --check
python -B verification/replay.py
```

`replay.py` memakai direktori temporer dan membandingkan 16 keluaran perhitungan dengan berkas P5 asli. Perbedaan versi pustaka, platform, dan aritmetika titik mengambang dapat mengubah digit akhir sehingga pemeriksaan byte bersifat ketat. Rincian lingkungan ada di `notes/typesetting.json` dan hasil eksekusi di `notes/replay.txt`. Arsip ini memuat data dan bukti P1–P5. Untuk membangun ulang seluruh riwayat penelitian sampai sebelum P5, gunakan distribusi masing-masing yang tercatat di `notes/provenance.json`.

## Menggambar ulang

```sh
python -B verification/TBP_Legacy_Restored.py
python -B verification/figure_6.py figure6_baru
```

Skrip pertama membuat direktori baru dan ZIP figur 1–5. Skrip kedua mengharuskan nama direktori keluaran yang belum ada. Keduanya menjaga figur edisi naskah tetap utuh. Berkas PNG hanya untuk pemakaian terpisah.

