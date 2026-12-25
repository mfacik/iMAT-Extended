iMAT Tool - seyrek matris duzeltmesi
==================================
Yalnizca gonderdiginiz pipeline_common.py surumu icin hazirlanmistir.

1. Araci tamamen kapatin.
2. D:\Bioinf\imat_tool\app\pipeline_common.py dosyasini yedekleyin.
3. ZIP icindeki pipeline_common.py dosyasini D:\Bioinf\imat_tool\app\ konumuna kopyalayin.
4. Istege bagli: test_sparse_imat.py dosyasini ayni app klasorune kopyalayin.
5. PowerShell:
   cd D:\Bioinf\imat_tool\app
   & "..\python\python.exe" test_sparse_imat.py GLPK
   PASS gorulurse kucuk iMAT testleri ayni amac fonksiyonunu vermistir.
6. Araci yeniden acin ve GLPK, tek worker ile expression-only analizi baslatin.
7. Geri almak icin araci kapatip orijinal pipeline_common.py dosyasini geri yukleyin.

TROPPO/COBAMP site-packages dosyalarina dokunmayin.
Mevcut solver, epsilon, tolerance, esikler ve reaksiyon sirasi korunmustur.
Ayni optimal objective degeri icin birden fazla optimal reaksiyon kumesi olabilir;
ozellikle alternatif optimum durumlarinda ayni binary cikti garanti edilmez.
Mevcut checkpoint yeniden kullanimi korunur. Yeni kodu gercekten sinamak icin
testi yeni/temiz bir sonuc alaninda yapin; eski sonuclari silmeyin.

Yerel dogrulama: orijinal kaynakla 120 kucuk matris ve metadata karsilastirmasi;
12 SciPy MILP amac fonksiyonu karsilastirmasi; sahte constraint ile CSR aktarimi;
hata boyutunda sentetik seyrek matris kurulumu. Gercek Windows GLPK/Gurobi
ve Human-GEM testi bu ortamda yapilamadi. Bu nedenle once kucuk smoke test.
GLPK MILP cozumu matris olusturma sonrasi uzun surebilir ve kendi RAM'ini kullanir.
