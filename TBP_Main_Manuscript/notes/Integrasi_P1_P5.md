# Catatan integrasi untuk penulis

## Arah naskah

Pertanyaan pembuka berasal dari dua manuskrip awal berbahasa Indonesia yang membahas parameter fundamental serta sektor quark dan proton. Adakah hubungan terukur antara massa, kekuatan interaksi dan gravitasi yang mengikuti dari cara ruang menyimpan dan menyalurkan energi? Bagian I membawa pembaca dari pertanyaan itu ke contoh pengukuran rasio massa dan kuat gravitasi tanpa satuan. Perhitungan pada satu sel kemudian memberi uji yang dapat dirancang tanpa memilih nilai massa partikel sebagai sasaran.

Judul, identitas penulis, bahasa naskah utama, format A4 dua kolom, dan urutan I–X mengacu pada V2.2. Abstrak menyampaikan motivasi, hasil konstruktif, lingkup uji rasio, dan pengukuran silang yang diusulkan. Ruang lingkup suatu hasil dijelaskan dekat dengan persamaan yang menghasilkannya. Nomor lama dipakai untuk mempermudah penelusuran. Nomor yang tetap tidak menyatakan bahwa seluruh tafsir lama ikut dipertahankan.

## Peta hasil

Tabel di bawah menunjuk berkas di dalam `data/`. Naskah teknis lengkap di direktori setiap tahap menyimpan pembuktian, kondisi batas, dan definisi tambahan. Kumpulan `results/` di tiap tahap berisi keluaran asli tahap itu.

| Tahap | Sumbangan utama ke naskah | Lokasi naskah | Bukti yang dapat dibuka |
|---|---|---|---|
| P1 | Pemisahan hitungan geometri, postulat saturasi, dan normalisasi. Batas bawah retensi pada kelas pelepasan lebih luas. Neraca kerja dan uji riwayat kosmologis. | II–V, S1, VII, VIII, 85a–85d | `P1/assumptions.psv`, `P1/nogo.psv`, `P1/results/extended.csv`, `P1/results/signed_work.csv` |
| P2 | Perbandingan rugi antarpreparasi, faktorisasi spektrum, respons diagonal, syarat tiga garis dan hubungan frekuensi dengan satuan energi. | V, S2–S4, VI–VIII | `P2/results/bernstein.csv`, `P2/results/spectrum.json`, `P2/results/bridge.csv` |
| P3 | Relaksasi dukungan, deret semua orde, galat pemotongan, celah elastis, respons kutub saat kontak aktif, konsekuensi penerapan hukum yang sama pada W dan proton. | V, S5–S6, VI, VIII setelah 74 | `P3/results/feedback_orders.csv`, `P3/results/mass_series.csv`, `P3/results/pole_series.csv`, `P3/results/order_comparison.csv` |
| P4 | Rotasi internal, energi minimum pada muatan tetap, persiapan terpandu, penanda fase, hubungan jam dengan gravitasi, uji rasio dan ketergantungan antarbesaran. | V, S7–S8, VII–VIII | `P4/results/charge.csv`, `P4/results/markers.csv`, `P4/results/hinges.csv`, `P4/results/pairwise.csv` |
| P5 | Gaya total nol pada sambungan, akses melalui perubahan kontak, transfer klasik dan kuantum, uji panjang dan rugi ujung, gaya dinding dan batas ruang luar. | V, S9–S17, VIII–X, Figur 6 | `P5/claims.psv`, `P5/results/link.csv`, `P5/results/covariance.csv`, `P5/results/force_checks.csv`, `P5/results/space.csv` |

## Sintesis tiga hipotesis

- **H3, konstruksi.** Satu jalur yang mengembalikan gelombang memungkinkan gaya bulk dan gaya medan balik saling menghapus. Sambungan diam sementara komponen internal dan gelombang berdiri tetap bergerak. Perubahan kontak memungkinkan preparasi yang pada kontak tetap tidak dapat dicapai dari proyeksi nol.
- **H2, lingkup pernyataan lama.** Redaman menuju peluruhan lengkap tetap berlaku pada kontras terkopel dengan jalur keluar murni. Perluasan kesimpulan itu ke semua kondisi batas terbantahkan oleh solusi resonan S10. Keberadaan energi internal yang tertahan juga belum menentukan radius luar.
- **H1, informasi fisik.** Satu panjang ideal dapat menyeleksi paling banyak satu sektor C atau N pada syarat yang dibuktikan. Persamaan S17 memberi produk energi dan waktu. Transformasi skala di VII tetap menyisakan kebebasan nilai dalam detik atau GeV. Muatan rotasi internal memiliki batas energi yang terukur dalam model. Penamaan sebagai muatan listrik, spin, warna, atau generasi memerlukan hukum transformasi dan interaksi yang sesuai.

Ketiga diagnosis menyangkut pertanyaan yang berbeda pada satu mekanisme. Pengamatan fase, fraksi energi, dan okupasi memberi pengujian silang. Ketiganya berbagi proyeksi matematis yang sama sehingga tidak dapat dihitung sebagai tiga validasi empiris independen.

## Cara membaca angka yang tampak berbeda

| Kuantitas | Nilai | Syarat dan arti |
|---|---|---|
| Ambang satu simpul | 1936/9 | Rasio eksak terhadap energi acuan pada postulat saturasi. |
| Ambang nominal | 215.111 GeV | Pembulatan tiga desimal untuk energi acuan 1 GeV. Pembentukan sinyal, respons detektor dan validasi empiris memerlukan informasi tersendiri. B41 tetap utuh. |
| Energi elektron | 0.51099916164 MeV | Evaluasi geometris dengan invers kopling 137.036000. |
| Energi elektron lokal | 0.51099916471 MeV | Memakai masukan invers kopling terukur 137.035999177. Figur 4 dan Tabel 1 memakai cabang lokal. |
| W | 80.37779812 dan 80.37779806 GeV | Hasil dua langkah dan kelanjutan relaksasi, berurutan. |
| Proton | 938.26212659 dan 938.26213180 MeV | Urutan yang sama. Pada kedua sektor, langkah pertama lebih dekat ke nilai pusat acuan. Pemilihan orde mengikuti galat teori. |
| Fraksi transfer pada ujung tetap | 0.4731847732 | Pembagi berupa energi osilator sesaat sebelum kontak berubah, atau okupasi lokal pada preparasi kuantum yang ditentukan. |
| Fraksi energi gelombang datang | Sekitar 6.72 per sejuta | Pada pulsa contoh, energi yang tersimpan 2.840901 dan energi datang 422763.788 dalam satuan tereduksi. |
| Fraksi transfer pada ujung bebas | 0.4622939935 | Cabang resonan pertama dengan panjang yang sesuai untuk ujung bebas. |

`comparison111.csv` menggunakan cabang historis sesuai nama kolom. Nilai `P5_history_only` mempertahankan keluaran historis P4. Untuk spektrum resonan lihat `gap_history.csv`. Baris spektrum belum diberi nama partikel. Angka massa pada Tabel 1 memakai aturan materi yang diuji secara terpisah. Rasio elektron–muon, elektron–proton, dan muon–proton berada di luar interval kotak lima ketidakpastian yang dikutip pada cabang ideal terelaksasi. Hasil ini menguji penetapan bersama yang bersangkutan. Interval tersebut tidak menyatakan signifikansi gabungan dengan kovariansi penuh.

## Lima standar dan batas inferensi

| Standar | Bukti dan batas |
|---|---|
| Landasan empiris | Definisi observabel, konvensi massa, PDG, CODATA dan pembanding kosmologi dijelaskan dalam VI–VIII serta Tabel 1. Keluaran internal yang belum memiliki pengukuran sepadan dibiarkan tanpa pembanding. |
| Ketelitian matematis | Aksi, syarat batas, neraca kerja, proyeksi, konvergensi dan galat dinyatakan bersama domain masing-masing. Hubungan fase berlaku untuk mode dan terminasi yang ditentukan. |
| Koherensi fisik | Energi datang, energi tersimpan, kerja sakelar, dan energi eksitasi di atas keadaan dasar dipisahkan. Tanda balik diturunkan dari relaksasi. Tanda awal per sektor dan identifikasi koreksi dengan loop teori medan belum diturunkan dari aksi tersebut. |
| Keandalan komputasi | Arsip induk dan hasil P1–P5 ditelusuri. Tujuh perhitungan P5 menghasilkan 16 berkas identik pada lingkungan yang dicatat. Beda hingga, perhitungan pulsa dan kovarians pada kisi menguji sumber galat yang berbeda. |
| Falsifiabilitas | Bagian IX memisahkan pengukuran frekuensi dari pengukuran transfer. Uji mengharuskan penentuan impedansi, waktu tempuh, konfigurasi awal, serta rugi ujung. Bukti simulasi belum menjadi hasil pengukuran alat. |

## Integritas berkas

`provenance.json` mencatat sumber. `source_map.csv` memetakan salinan teknis ke anggota ZIP induk. `source_checks.txt` mencatat pemeriksaan sumber. `typesetting.json` merangkum pemeriksaan PDF dan `replay.txt` menyimpan hasil eksekusi. Lima pasang figur lama identik dengan versi sumber. Figur 6 dibuat dari data P5 serta skema gelombang berdiri yang diberi label sebagai ilustrasi. Register `data/protected.csv` mencakup 15 berkas sumber yang sesuai dengan tujuh studi fenomenologi. Revisi ini tidak mengubah satu pun di antaranya.

