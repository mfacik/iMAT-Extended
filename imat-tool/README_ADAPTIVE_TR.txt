Human-GEM iMAT - Adaptive Run Efficiency (gelistirme yamasi)
==========================================================

KURULUM
1. Devam eden analizin tamamlanmasini bekleyin veya uygulamanin kendi Cancel run
   butonuyla durdurun. Bitmis checkpoint'ler korunur. Araci tamamen kapatin.
2. D:\Bioinf\imat_tool\app klasorunun yedegini alin.
3. ZIP'i D:\Bioinf\imat_tool klasorune cikarin. ZIP'in icinde app klasoru var.
   Dosyalari birlestirin ve soruldugunda degistirin. model, Python, demo ve sonuc
   klasorleri bu yamada yok; silmeyin.
4. app icindeki TEST_RESOURCE_MANAGER.bat dosyasini cift tiklayin.
   11 testin OK sonucunu kontrol edin.
5. Araci normal sekilde acin. Solver adiminda Run efficiency bolumunu bulun.
   Worker limit = Adaptive (automatic) secin. Isterseniz manuel bir ust sinir secin.
6. Ilk denemeyi 8 ornekli demo ile yapin; Run log ve resource satirlarini izleyin.

MIMARI
- GLPK icin bir worker = bir cozum; Gurobi icin CPU slotlari baslangictaki
  bellege uygun worker sayisina bolunur (solver threads run_info.json'da).
- Ilk worker baslatilir, diger worker'lar anlik kaynaklar ve tahmini bellek
  buyume payi uygun oldugunda baslar. CPU slotlarindan biri OS/GUI icin ayrilir.
- Worker modelini bir kez yukler, bitirdigi ornegin checkpoint'ini ve shard'ini
  yazar, sonra siradaki ornegi alir. Ana proses sira ve optimal durum kontrolu yapar.
- GLPK icin 4 GiB, Gurobi icin 6 GiB planlama tahmini; RAM/commit rezervi
  2 GiB veya toplam belleğin %10'u (hangisi buyukse). CPU hedefi %90.
  Bunlar olculmus garanti veya sert sinir degil; cozum RAM'i artabilir.
- Auto Windows/Linux'ta olcum yapar; bellek bilinmiyorsa tek worker.
- Opsiyonel gelismis ortam degiskenleri:
  IMAT_WORKERS=auto veya pozitif islem siniri
  IMAT_WORKER_RAM_GIB=4 (tahmin, RAM limiti degil)
  IMAT_CPU_TARGET=90 (yeni worker kabul hedefi, CPU kotasi degil)
- Devam eden MILP'ler kaynak dusuklugunde otomatik sonlandirilmaz. Kullanici
  iptali eski mekanizmayi kullanir; yeni run mevcut checkpoint'leri kullanabilir.
- Gercek solver verbosity ayari denenir. MILP build/solve asamalari, sure ve
  anlik kaynaklar loglanir. Gap, solver'in urettigi loga baglidir.

DOGRULAMA
Yerelde 11 kaynak/scheduler testi gerceklestirildi; subprocess'ler ile dinamik
ramp, RAM/CPU kapilari, manual limit, iptal, hata ve thread butcesi test edildi.
Ayrica stub solver ile gercek parent/worker protokolu, matris ve ornek sirasi,
NaN, basinda sifir olan ID ve 1/4 worker sonucu karsilastirildi.
Python kodlari derlendi. Gercek Windows, NiceGUI, GLPK/Gurobi veya Human-GEM
calismasi bu ortamda dogrulanamadi.

Opsiyonel kurulu ortam entegrasyon testi (PowerShell, app klasorunden):
  & "..\python\python.exe" test_adaptive_pipeline.py
Bu test MOCK ile iki worker sinirini karsilastirir; biyolojik bulgu degildir.
Orijinal sparse smoke testi:
  & "..\python\python.exe" test_sparse_imat.py GLPK

Bilimsel iMAT denklemleri, epsilon, tolerance, esikler, Fisher ve reporter-like
hesaplari degistirilmedi. Gurobi thread sayisi ve islem sirasi alternatif optimum
reaksiyon kumelerini etkileyebilir. Tam olcek bilimsel esdegerlik testi gereklidir.
Bu gelistirme GLPK'nin tek bir zor MILP problemini daha hizli cozmesini garanti
etmez; esas kazanc paralel ornekler ve tekrar model yuklememektir.

GERI ALMA: Araci kapatip yedek app klasorunu geri yukleyin. Sonuclari veya
checkpoint'leri silmeyin.
