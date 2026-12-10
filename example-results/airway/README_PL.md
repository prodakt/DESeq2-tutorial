# Airway — przykładowe wyniki analiz

[Opis angielski](README.md) · [Tutorial PL](../../tutorials/airway/README.md) · [Skrypt PL](../../tutorials/airway/airway.R)

Zestaw obejmuje wybrane wyniki z archiwów `airway_res.zip` i `run_20261210_110450.zip` oraz dwóch osobno dostarczonych obiektów RDS g:Profiler. Dane pochodzą z udokumentowanego uruchomienia z 10 grudnia 2026 r. (airway 1.32.0, DESeq2 1.52.0; baza g:Profiler `e114_eg62_p19_9dc92ac8`). [Manifest](manifest.csv) rozróżnia kopie oryginalnych plików od zestawień i rycin odtworzonych z zapisanych wyników. Nie wykonano nowego dopasowania modeli ani zapytań do serwera.

- [Część I](01-workshop/): wyniki warsztatowe, tabele, ryciny i listy genów.
- [Część II](02-scientific-exploration/): porównania 13 wariantów DEG, w tym 8 kombinacji, oraz wyniki g:Profiler.
- [Odtwarzalność](03-reproducibility/): obiekty RDS, parametry i wersje oprogramowania.

| Zakres porównania | Wspólne geny / suma zbiorów | Wspólne terminy / suma zbiorów |
|---|---:|---:|
| 8 kombinacji | 833 / 1038 | 109 / 148 |
| 13 wariantów | 182 / 1136 | 5 / 158 |

Referencyjna lista zawiera 951 DEG (490 Up, 461 Down). Terminy porównano przy wspólnym tle, według źródła i ID. Wynik części wspólnej zależy od definicji wariantów; szczególnie silny wpływ ma próg wielkości efektu. Własne tło referencyjne dało 124 terminy g:SCS, wspólne 118, a domyślne 415. Przy identycznym własnym tle g:SCS, FDR i Bonferroni dały odpowiednio 124, 875 i 200 terminów; nietypowa kolejność wymaga dodatkowego sprawdzenia przed uogólnieniem. W obu pełnych ordered queries wszystkie skorygowane p wynosiły 1 (22 768 zwróconych terminów, zero istotnych). To nie jest błąd komunikacji. Dodatkowy eksperyment z rankingami jest opcjonalny i nie został jeszcze wykonany.

Oryginalne czterozbiorowe Venny zachowano z sufiksem `_original`; odtworzone wykresy opisane jako „exact regions” przedstawiają dokładne liczebności rozłącznych przecięć w formie słupków, a nie geometrycznych diagramów Venna. Wykresy UpSet i nowe podsumowania odtworzono z archiwalnych tabel. Wyniki nie są wzorcem obowiązkowym dla innych wersji pakietów.

Do analizy offline użyj `source("scripts/03_explore_archived_airway.R")` z katalogu głównego repozytorium. Surowe zliczenia należy wyeksportować z pakietu `airway` przez `scripts/01_export_airway_inputs.R`; znormalizowane zliczenia nie są danymi wejściowymi. Nowe skrypty wymagają jeszcze sprawdzenia wykonania w R.
