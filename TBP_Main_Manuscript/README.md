# TBP — Materi Reproduksibilitas Komputasional P1–P5

Naskah teori utama tersedia di [SSRN, abstract 6953858](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6953858). Repositori ini khusus menyediakan materi pendukung untuk reproduksibilitas dan verifikasi independen, bukan salinan PDF ataupun sumber LaTeX naskah utama.

## Isi

- `data/P1/` hingga `data/P5/`: register ilmiah, derivasi teknis dalam LaTeX, dan keluaran numerik asli setiap tahap. Catatan teknis mendukung penelusuran asumsi, batas validitas, dan hasil.
- `figures/`: enam pasang figur PDF dan PNG sebagai referensi reproduksi.
- `notes/`: provenance, peta sumber, indeks persamaan, catatan teknis, dan riwayat pengujian.
- `verification/`: pemeriksaan integritas, perhitungan ulang P5, kode model, skrip figur dan dependensi.

Keluaran numerik dan skrip model asli tetap utuh. Metadata naskah merupakan catatan edisi P1–P5 yang diberikan penulis, bukan verifikasi terhadap versi eksternal yang saat ini dihosting SSRN.

## Pemeriksaan dan reproduksi

Jalankan dari direktori ini menggunakan Python 3.12:

```bash
python -B verification/check.py
python -m venv .venv
source .venv/bin/activate
python -m pip install -r verification/requirements.txt
python -B verification/TBP_Legacy_Restored.py --check
python -B verification/replay.py
```

Pemeriksaan pertama hanya membutuhkan pustaka standar Python. Replay memakai direktori temporer dan mewajibkan 16 keluaran P5 yang kemudian dibandingkan byte-for-byte. Perbedaan versi pustaka/platform dapat memengaruhi byte hasil komputasi. Untuk meregenerasi seluruh riwayat P1–P5 diperlukan distribusi sebelumnya yang tercatat di `notes/provenance.json`.

## Regenerasi figur

```bash
python -B verification/TBP_Legacy_Restored.py
python -B verification/figure_6.py figure6_baru
```

Jalankan pada salinan kerja; keluaran ditulis ke lokasi baru tanpa mengubah figur referensi. Reproduksibilitas komputasional tidak membuktikan validitas empiris teori: uji observasional/eksperimental independen diperlukan untuk menguji dan berpotensi memfalsifikasi prediksinya. Lihat README utama dan register keputusan/residual untuk konteks dan batas validitas.
