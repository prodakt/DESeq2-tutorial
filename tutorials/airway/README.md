# Analiza różnicowej ekspresji genów (DEG) i adnotacja funkcjonalna danych RNA-Seq z eksperymentu airway

Ten tutorial opisuje krok po kroku analizę danych RNA-Seq z ludzkich komórek mięśni gładkich dróg oddechowych (*human airway smooth muscle cells*) poddanych działaniu deksametazonu. Wykorzystujemy pakiet `DESeq2` do identyfikacji genów różnicowo eksprymowanych (DEG, *Differentially Expressed Genes*), `ggplot2` i `pheatmap` do wizualizacji danych oraz `gprofiler2` do analizy wzbogacenia funkcjonalnego (GO, KEGG, Reactome).

Tutorial stanowi odpowiednik [analizy danych Pasilla](../pasilla/README.md), rozszerzony o analizę eksperymentu sparowanego, stabilizację oszacowań log2 fold change, adnotację genów człowieka i dobór tła statystycznego w analizie funkcjonalnej. Podstawą metodyczną są oficjalne materiały Bioconductora: [rnaseqGene](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html) oraz [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

Skrypt [airway.R](airway.R) zawiera te same fragmenty kodu w tej samej kolejności, z numerowanymi sekcjami RStudio.

> **Jak korzystać z tutorialu?** Uruchamiaj fragmenty kodu R kolejno, w jednej sesji R/RStudio. Każdy kolejny etap korzysta z obiektów utworzonych wcześniej. Nie trzeba pobierać plików FASTQ ani samodzielnie mapować odczytów. Dostęp do Internetu jest potrzebny podczas instalacji pakietów oraz analizy g:Profiler. Sekcje oznaczone jako rozszerzenia można pominąć bez wpływu na podstawową analizę.

## Spis treści

1. [Wprowadzenie](#1-wprowadzenie)
2. [Wymagane pakiety R](#2-wymagane-pakiety-r)
3. [Wczytywanie i przygotowanie danych](#3-wczytywanie-i-przygotowanie-danych)
4. [Projekt eksperymentu i obiekt DESeqDataSet](#4-projekt-eksperymentu-i-obiekt-deseqdataset)
5. [Kontrola jakości i eksploracja danych](#5-kontrola-jakości-i-eksploracja-danych)
6. [Analiza różnicowej ekspresji z DESeq2](#6-analiza-różnicowej-ekspresji-z-deseq2)
7. [Filtrowanie wyników i identyfikacja DEG](#7-filtrowanie-wyników-i-identyfikacja-deg)
8. [Adnotacja genów](#8-adnotacja-genów)
9. [Wizualizacja wyników](#9-wizualizacja-wyników)
10. [Analiza funkcjonalna z gprofiler2](#10-analiza-funkcjonalna-z-gprofiler2)
11. [Analizy dodatkowe i dyskusja](#11-analizy-dodatkowe-i-dyskusja)
12. [Eksport wyników i odtwarzalność](#12-eksport-wyników-i-odtwarzalność)
13. [Podsumowanie](#13-podsumowanie)
14. [Literatura i materiały źródłowe](#14-literatura-i-materiały-źródłowe)

## 1. Wprowadzenie

### 1.1. Kontekst biologiczny

Dane pochodzą z pracy Himes i współpracowników (2014), w której badano odpowiedź transkryptomiczną pierwotnych ludzkich komórek mięśni gładkich dróg oddechowych (ASM) na deksametazon, syntetyczny glikokortykosteroid. Komórki pochodzące od czterech dawców poddano działaniu 1 µM deksametazonu przez 18 godzin lub odpowiedniego nośnika w grupie kontrolnej.

Pakiet `airway` udostępnia osiem próbek tego eksperymentu: po jednej próbce kontrolnej i jednej poddanej działaniu deksametazonu dla każdej z czterech linii komórkowych. Dane źródłowe są dostępne w GEO pod numerem [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).

### 1.2. Cel analizy

Chcemy odpowiedzieć na pytanie, które geny zmieniają ekspresję pod wpływem deksametazonu po uwzględnieniu różnic pomiędzy liniami komórkowymi. Następnie ocenimy, czy wśród zidentyfikowanych genów występuje nadreprezentacja określonych funkcji, procesów lub szlaków biologicznych.

| Linia komórkowa (`cell`) | Kontrola (`untrt`) | Deksametazon (`trt`) |
|---|---|---|
| N61311 | SRR1039508 | SRR1039509 |
| N052611 | SRR1039512 | SRR1039513 |
| N080611 | SRR1039516 | SRR1039517 |
| N061011 | SRR1039520 | SRR1039521 |

Mamy zatem cztery biologiczne pary próbek, a nie osiem niezależnych dawców. W modelu statystycznym uwzględnimy identyfikator linii komórkowej jako czynnik blokujący.

### 1.3. Schemat analizy

```mermaid
flowchart TD
    A[airway: surowe zliczenia i metadane] --> B[Kontrola danych i filtrowanie]
    B --> C[DESeqDataSet: cell + dex]
    C --> D[VST, PCA i odległości próbek]
    C --> E[Normalizacja, dyspersja, model NB]
    E --> F[Test Walda i korekta BH]
    F --> G[DEG i adnotacja genów]
    G --> H[MA, Volcano, heatmap, counts plot]
    G --> I[g:Profiler: GO, KEGG, Reactome]
    H --> J[Eksport wyników]
    I --> J
```

## 2. Wymagane pakiety R

Przed rozpoczęciem analizy upewnij się, że masz zainstalowane R i RStudio. Pakiety Bioconductora instalujemy przez `BiocManager`, a pakiety CRAN przez `install.packages()`. Instalację wykonujemy tylko wtedy, gdy pakietu brakuje. Wersje R i Bioconductora muszą być zgodne ze sobą.

```r
# Instalacja BiocManager, jeżeli jest potrzebny
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

# Pakiety Bioconductor
bioc_packages <- c("airway", "DESeq2", "SummarizedExperiment",
                   "apeglm", "AnnotationDbi", "org.Hs.eg.db")

# Pakiety CRAN
cran_packages <- c("RColorBrewer", "pheatmap", "ggplot2", "dplyr",
                   "ggrepel", "gprofiler2", "svglite")

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

# Ładowanie bibliotek
library(airway)
library(DESeq2)
library(SummarizedExperiment)
library(RColorBrewer)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(gprofiler2)
```

`apeglm` wykorzystamy do stabilizacji wielkości efektu, a pakiety `AnnotationDbi` i `org.Hs.eg.db` do lokalnego mapowania identyfikatorów. Będziemy odwoływać się do ich funkcji przez `::`, aby uniknąć konfliktów nazw.

```r
# Sprawdzenie środowiska
R.version.string
BiocManager::version()
packageVersion("DESeq2")
packageVersion("airway")
packageVersion("gprofiler2")

# Ustaw katalog główny swojego repozytorium (jeżeli potrzeba).
# Przykład lokalny autora tutorialu – odkomentuj i dostosuj ścieżkę:
# setwd("D:/GIT/GitHub/DESeq2-tutorial/")
getwd()
out_dir <- file.path("results", "airway")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
```

## 3. Wczytywanie i przygotowanie danych

### 3.1. Wczytanie obiektu airway

W przeciwieństwie do pakietu `pasilla`, w którym wczytywaliśmy macierz zliczeń i metadane z oddzielnych plików, `airway` udostępnia gotowy obiekt klasy `RangedSummarizedExperiment`. Integruje on trzy rodzaje informacji: macierz pomiarów, opis próbek oraz informacje o cechach genomowych (genach).

```r
# Wczytanie danych z zainstalowanego pakietu
data("airway", package = "airway")
se <- airway

# Podstawowe informacje o obiekcie
class(se)
se
dim(se)
assayNames(se)
```

W standardowym zbiorze `airway` obiekt zawiera 64 102 cechy genomowe i osiem próbek. Nie wszystkie cechy mają wykrywalną ekspresję. Dokładne wymiary należy sprawdzić w posiadanej wersji pakietu.

### 3.2. Macierz surowych zliczeń

```r
# Wiersze = geny; kolumny = próbki
cts <- assay(se)
dim(cts)
head(cts)
head(rownames(cts))
colnames(cts)

# Zliczenia muszą być nieujemne, całkowite i bez braków
stopifnot(all(is.finite(cts)), all(cts >= 0),
          all(cts == floor(cts)), !anyDuplicated(rownames(cts)))
```

DESeq2 wymaga surowych zliczeń (w tym przypadku liczby fragmentów przypisanych do genów), a nie wartości TPM, FPKM, CPM, logarytmów czy wcześniej znormalizowanej macierzy. Metoda sama wyznacza współczynniki normalizacyjne oraz modeluje zależność między średnią i wariancją zliczeń.

### 3.3. Metadane próbek

```r
coldata <- as.data.frame(colData(se))
coldata
coldata[, c("cell", "dex")]

# Czy próbki w macierzy i metadanych są identyczne i w tej samej kolejności?
stopifnot(identical(colnames(cts), rownames(coldata)))

# Układ eksperymentu
with(coldata, table(cell, dex))
```

Zmienna `cell` identyfikuje linię komórkową/dawcę, a `dex` oznacza warunek eksperymentalny (`untrt` lub `trt`). Inne pola w metadanych dokumentują pochodzenie próbek; nie wszystkie są potrzebne w modelu. Kolumna `albut`, jeśli występuje, nie różnicuje ośmiu próbek tego zbioru.

### 3.4. Informacje genomowe

```r
# Zobacz, jak zapisano regiony genomowe genów
head(rowRanges(se), 3)
head(rowData(se))
```

Identyfikatory genów są zapisane w systemie Ensembl (np. ENSG...). Zachowamy je jako podstawowy klucz danych, również po dodaniu symboli genów. Pakiet zawiera historyczną adnotację genomową; współczesne bazy mogą nie rozpoznawać części identyfikatorów. Nie należy traktować nowych adnotacji jako dokładnego odtworzenia wersji użytej do zliczania odczytów.

## 4. Projekt eksperymentu i obiekt DESeqDataSet

### 4.1. Formuła projektowa

DESeq2 integruje zliczenia, metadane i opis modelu w obiekcie `DESeqDataSet`. Zastosujemy wieloczynnikowy model addytywny:

```r
# Jawne ustawienie poziomów faktorów
se$cell <- factor(se$cell)
se$dex <- factor(se$dex, levels = c("untrt", "trt"))
stopifnot(!anyNA(se$cell), !anyNA(se$dex))
stopifnot(all(table(se$cell, se$dex) == 1))

# Kontrola macierzy modelu
model_matrix <- model.matrix(~ cell + dex, data = as.data.frame(colData(se)))
model_matrix
stopifnot(qr(model_matrix)$rank == ncol(model_matrix))

# Budowa obiektu bezpośrednio z SummarizedExperiment
dds <- DESeqDataSet(se, design = ~ cell + dex)
dds
design(dds)
levels(dds$dex)
```

Model `~ cell + dex` opisuje efekt deksametazonu po uwzględnieniu różnic między liniami komórkowymi. Na skali logarytmicznej zakłada wspólny efekt leczenia dla tych linii. Nie testuje oddzielnego efektu dla każdej z nich. Model z interakcją `~ cell * dex` byłby w tym układzie nasycony (jedna próbka na kombinację), co nie pozwala na zwykłą estymację dyspersji z reszt modelu.

Poziom referencyjny `untrt` oznacza, że dodatni log2FoldChange będzie odpowiadał wyższej ekspresji w komórkach poddanych działaniu deksametazonu.

> Alternatywnie można użyć `DESeqDataSetFromMatrix(countData = cts, colData = as.data.frame(colData(se)), design = ~ cell + dex)`. W tym tutorialu wybieramy bezpośredni import, ponieważ zachowuje także informacje genomowe. Nie uruchamiamy obu konstruktorów kolejno.

### 4.2. Wstępne filtrowanie genów (pre-filtering)

Geny o bardzo małych zliczeniach dostarczają mało informacji do analizy i zwiększają jej koszt obliczeniowy. Przyjmujemy przejrzystą regułę dydaktyczną: zachowujemy gen, jeśli ma co najmniej 10 zliczeń w co najmniej czterech próbkach (liczba próbek w jednej grupie). Nie wymagamy obecności ekspresji w obu grupach, ponieważ odpowiedź na działanie leku może obejmować włączenie lub wyciszenie genu.

```r
n_genes_original <- nrow(dds)
min_samples <- min(table(dds$dex))
keep <- rowSums(counts(dds) >= 10) >= min_samples

dds <- dds[keep, ]
cat("Liczba genów przed filtrowaniem:", n_genes_original, "\n")
cat("Liczba genów po filtrowaniu:", nrow(dds), "\n")
cat("Liczba odrzuconych genów:", sum(!keep), "\n")

# Zachowanie obiektu przed dopasowaniem modelu do późniejszego porównania
dds_input <- dds
```

To nie jest uniwersalny próg i może różnić się od przykładu w `rnaseqGene`. Pre-filtering jest oddzielnym etapem od niezależnego filtrowania (*independent filtering*) wykonywanego podczas `results()`. Ustal regułę przed oglądaniem wyników testów, aby nie dobierać jej do pożądanego rezultatu.

## 5. Kontrola jakości i eksploracja danych

### 5.1. Wielkość bibliotek i liczba wykrytych genów

Analiza macierzy zliczeń pozwala na kontrolę jakości na poziomie ekspresji. Nie zastępuje jednak wcześniejszej oceny jakości odczytów, mapowania ani składu bibliotek. Do obliczenia wskaźników dla całej biblioteki wykorzystujemy macierz przed filtrowaniem.

```r
sample_qc <- data.frame(
  sample = colnames(cts),
  cell = se$cell,
  dex = se$dex,
  library_size = colSums(cts),
  detected_genes = colSums(cts > 0)
)
sample_qc

library_plot <- ggplot(sample_qc, aes(x = sample, y = library_size / 1e6,
                                      fill = dex)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c(untrt = "#4575B4", trt = "#D73027")) +
  labs(x = "Sample", y = "Assigned fragments (millions)",
       fill = "Treatment", title = "Library sizes") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(library_plot)

# Wspólny motyw i kolory wykresów publikacyjnych
treatment_colors <- c(untrt = "#4575B4", trt = "#D73027")
theme_publication <- function(base_size = 12) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
          plot.title = element_text(face = "bold"),
          legend.position = "bottom")
}
```

Różna liczba przypisanych fragmentów nie musi oznaczać problemu technicznego; to jeden z powodów, dla których normalizacja jest niezbędna. Nie usuwamy próbek automatycznie na podstawie jednego wykresu.

### 5.2. Transformacja stabilizująca wariancję (VST)

W surowych zliczeniach duża średnia zwykle wiąże się z dużą wariancją. Dla eksploracji danych wykorzystujemy transformację stabilizującą wariancję, aby ograniczyć dominację silnie eksprymowanych genów w analizie odległości i PCA.

```r
# Normalizacja wstępna do eksploracji
# Właściwe testy nadal będą wykonane na surowych zliczeniach
dds <- estimateSizeFactors(dds)

# Wstępna eksploracja bez korzystania z informacji o projekcie
vsd_qc <- vst(dds, blind = TRUE)
head(assay(vsd_qc))

# Alternatywna transformacja (opcjonalna; wolniejsza)
# rld_qc <- rlog(dds, blind = TRUE)
```

`blind = TRUE` pozwala ocenić dane bez uwzględniania formuły projektowej podczas estymacji trendu dyspersji. Jeśli duża część genów naprawdę zmienia ekspresję między warunkami, takie podejście może zawyżyć estymowany poziom zmienności. Po dopasowaniu modelu wykorzystamy również `blind = FALSE`.

### 5.3. PCA Plot (Principal Component Analysis)

PCA redukuje wymiarowość danych, umożliwiając przedstawienie próbek jako punktów na wykresie. Pierwsze dwie składowe reprezentują dwa kierunki największej zmienności wśród wybranych genów. `plotPCA()` domyślnie wykorzystuje 500 genów o największej wariancji w danych przetransformowanych.

```r
pca_data <- plotPCA(vsd_qc, intgroup = c("dex", "cell"),
                    ntop = 500, returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)
# Standardowy wykres DESeq2 jako punkt odniesienia
print(plotPCA(vsd_qc, intgroup = c("dex", "cell")))
# Identyfikatory próbek – kolumna name pochodzi z plotPCA()
pca_data$sample <- pca_data$name

pca_plot <- ggplot(pca_data, aes(PC1, PC2)) +
  geom_line(aes(group = cell), color = "grey65", linewidth = 0.5) +
  geom_point(aes(color = dex, shape = cell), size = 4) +
  geom_text_repel(aes(label = sample), size = 3, seed = 42,
                  max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = treatment_colors,
                     labels = c(untrt = "Untreated", trt = "Treated")) +
  labs(title = "PCA of airway samples (VST)",
       x = paste0("PC1: ", percent_var[1], "% variance"),
       y = paste0("PC2: ", percent_var[2], "% variance"),
       color = "Treatment", shape = "Cell line") +
  coord_equal() + theme_publication()
print(pca_plot)
```

Kolor oznacza warunek eksperymentalny, kształt linię komórkową (dawcę), a etykieta identyfikator próbki SRR. Linie łączą próbki należące do tego samego dawcy. Zwróć uwagę zarówno na efekt działania leku, jak i różnice pomiędzy liniami komórkowymi. VST nie usuwa efektu `cell`, a PCA nie jest testem różnicowej ekspresji. Procenty wariancji dotyczą genów użytych do obliczenia PCA.

### 5.4. Sample Distance Heatmap

Obliczamy odległość euklidesową między próbkami na podstawie macierzy VST. Niska odległość oznacza podobieństwo profili ekspresji. Wykres pozwala dostrzec strukturę grupowania próbek oraz ewentualne obserwacje odstające.

```r
sample_dists <- dist(t(assay(vsd_qc)))
sample_dist_matrix <- as.matrix(sample_dists)
sample_labels <- paste(vsd_qc$cell, vsd_qc$dex, sep = " / ")
rownames(sample_dist_matrix) <- colnames(sample_dist_matrix) <- sample_labels

sample_ann <- as.data.frame(colData(vsd_qc)[, c("cell", "dex")])
rownames(sample_ann) <- sample_labels
colors_dist <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

sample_heatmap <- pheatmap(
  sample_dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  annotation_col = sample_ann,
  col = colors_dist,
  main = "Sample distances (VST)",
  angle_col = 45, silent = TRUE
)
grid::grid.newpage()
grid::grid.draw(sample_heatmap$gtable)
```

## 6. Analiza różnicowej ekspresji z DESeq2

### 6.1. Model statystyczny

DESeq2 wykorzystuje uogólniony model liniowy (GLM) z rozkładem ujemnym dwumianowym. Dla każdego genu średnia oczekiwanych zliczeń zależy od wielkości biblioteki (współczynnika normalizacyjnego) i predyktorów w modelu. Wariancja jest opisywana przez średnią oraz dyspersję genu, dzięki czemu model uwzględnia nadmierną zmienność względem modelu Poissona.

W naszym przypadku oszacowanie efektu `dex` jest skorygowane o różnice w poziomie ekspresji pomiędzy liniami komórkowymi. Uproszczone równanie modelu: `log2(q) = intercept + cell_effect + dex_effect`, gdzie `q` oznacza oczekiwaną ekspresję po uwzględnieniu współczynnika normalizacyjnego. Model dopasowywany jest oddzielnie dla każdego genu.

### 6.2. Normalizacja – Size Factors

Domyślna normalizacja *median-of-ratios* wykorzystuje względne proporcje zliczeń genów między próbkami. Dla genów o dodatniej średniej geometrycznej wyznaczane są stosunki zliczeń do tej średniej; mediana stosunków w każdej próbce jest podstawą wyznaczenia współczynnika normalizacji. Metoda zakłada, że istnieje odpowiednio stabilna część transkryptomu pozwalająca oszacować względną skalę zliczeń.

```r
# Size factors oszacowano już podczas kontroli jakości
sizeFactors(dds)

# Znormalizowane zliczenia
norm_counts <- counts(dds, normalized = TRUE)
head(norm_counts)

normalization_tab <- data.frame(
  sample = colnames(dds),
  cell = dds$cell, dex = dds$dex,
  library_size = colSums(cts)[colnames(dds)],
  size_factor = sizeFactors(dds)
)
normalization_tab
```

Znormalizowane zliczenia można wykorzystać do opisu ekspresji tego samego genu w różnych próbkach. Nie korygują one automatycznie efektu dawcy, nie stanowią miary absolutnej liczby cząsteczek RNA i nie uwzględniają długości genu, dlatego nie należy ich bezpośrednio interpretować jako porównywalnych poziomów ekspresji różnych genów.

### 6.3. Uruchomienie głównej analizy DESeq

Funkcja `DESeq()` realizuje kolejne etapy: normalizację (jeśli nie została wcześniej wykonana), estymację dyspersji, dopasowanie modelu oraz testowanie współczynników. Dyspersje genów są stabilizowane z wykorzystaniem informacji o trendzie dla całego zbioru danych. W tym tutorialu używamy domyślnego testu Walda.

```r
dds <- DESeq(dds)
resultsNames(dds)
```

> Dydaktycznie można rozdzielić ten etap na `estimateSizeFactors()`, `estimateDispersions()` i `nbinomWaldTest()`. Nie ma potrzeby powtarzać tych obliczeń po wykonaniu `DESeq()`.

### 6.4. Pobranie wyników

Wskazujemy porównanie jawnie, aby uniknąć pomyłek dotyczących kierunku zmiany. Parametr `alpha = 0.05` określa docelowy próg FDR wykorzystywany podczas optymalizacji niezależnego filtrowania. **Uwaga:** nie jest to filtr nominalnych `pvalue` ani polecenie usunięcia wszystkich wierszy z `padj >= 0.05`. DESeq2 dobiera próg filtrowania na podstawie średnich znormalizowanych zliczeń, aby zwiększyć liczbę odrzuconych hipotez przy zadanym progu FDR; selekcję `padj < 0.05` wykonujemy jawnie później. `summary(res)` także korzysta z tego progu.

```r
padj_threshold <- 0.05
log2FC_threshold <- 1

res <- results(dds, contrast = c("dex", "trt", "untrt"),
               alpha = padj_threshold)
head(res)
summary(res)

# Definicje kolumn tabeli wyników
mcols(res)$description
```

| Kolumna | Znaczenie |
|---|---|
| `baseMean` | Średnia znormalizowanych zliczeń ze wszystkich próbek. |
| `log2FoldChange` | Oszacowany efekt deksametazonu na skali log2, po uwzględnieniu linii komórkowej. |
| `lfcSE` | Błąd standardowy oszacowania log2FoldChange. |
| `stat` | Statystyka testu Walda. |
| `pvalue` | Nominalna wartość p testu hipotezy o zerowym efekcie. |
| `padj` | Wartość p po korekcie Benjamini–Hochberg (BH). |

Log2FoldChange równe 1 oznacza dwukrotny wzrost, −1 dwukrotny spadek, a 0 brak zmiany w oszacowanej ekspresji. Korekta BH kontroluje oczekiwany odsetek fałszywych odkryć wśród odrzuconych hipotez przy odpowiednich założeniach; `padj < 0.05` nie oznacza 95% prawdopodobieństwa, że konkretny gen rzeczywiście zmienia ekspresję.

### 6.5. Stabilizacja log2FoldChange (LFC shrinkage)

Oszacowania dużych zmian przy niskich zliczeniach lub dużej niepewności mogą być niestabilne. Metoda `apeglm` wykorzystuje rozkład a priori, aby ograniczać takie ekstremalne oszacowania, zachowując dobrze wspierane duże efekty. Jest szczególnie przydatna do wizualizacji i rankingu genów.

```r
coef_name <- "dex_trt_vs_untrt"
stopifnot(coef_name %in% resultsNames(dds))
res_shrunk <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm")
head(res_shrunk)
```

Do podstawowej selekcji DEG używamy tabeli `res` z testu Walda. Oszacowania po shrinkage zapisujemy oddzielnie, aby nie mieszać kryteriów selekcji i interpretacji wykresów. `lfcSE` po zastosowaniu `apeglm` opisuje niepewność posteriorową, a nie klasyczny błąd standardowy estymatora z testu Walda.

## 7. Filtrowanie wyników i identyfikacja DEG

### 7.1. Konwersja do data.frame

```r
res_tab <- as.data.frame(res)
res_tab$gene_id <- rownames(res_tab)

# Łączenie po identyfikatorze, a nie na podstawie przypadkowej kolejności
idx <- match(res_tab$gene_id, rownames(res_shrunk))
stopifnot(!anyNA(idx))
res_tab$log2FC_shrunk <- res_shrunk$log2FoldChange[idx]
res_tab$lfcSD_shrunk <- res_shrunk$lfcSE[idx]

head(res_tab)
```

### 7.2. Brakujące wartości i independent filtering

Brak `padj` nie oznacza, że gen nie odpowiada na deksametazon. Może wynikać z niskiej średniej ekspresji i niezależnego filtrowania, braku zliczeń lub wykluczenia obserwacji z testowania przez diagnostykę odległości Cooka. Po wstępnym filtrowaniu genów przypadek samych zer nie powinien występować.

```r
na_summary <- data.frame(
  category = c("All analyzed genes", "Missing pvalue", "Missing padj only",
               "Available padj"),
  n = c(nrow(res_tab), sum(is.na(res_tab$pvalue)),
        sum(!is.na(res_tab$pvalue) & is.na(res_tab$padj)),
        sum(!is.na(res_tab$padj)))
)
na_summary
metadata(res)$filterThreshold

# Geny, dla których można zastosować ustalone kryteria selekcji
res_sig <- res_tab[!is.na(res_tab$padj) & is.finite(res_tab$log2FoldChange), ]
```

### 7.3. Progi i klasyfikacja genów

Przyjmujemy dwa kryteria dydaktyczne: `padj < 0.05` oraz `abs(log2FoldChange) > 1`. Pierwszy dotyczy istotności statystycznej, drugi wielkości oszacowanego efektu (zmiana większa niż dwukrotna). Próg wielkości efektu jest decyzją analityczną, a nie uniwersalną definicją znaczenia biologicznego.

```r
res_sig$significant <- "Not selected"
res_sig$significant[res_sig$padj < padj_threshold &
                     res_sig$log2FoldChange > log2FC_threshold] <- "Up-regulated"
res_sig$significant[res_sig$padj < padj_threshold &
                     res_sig$log2FoldChange < -log2FC_threshold] <- "Down-regulated"
res_sig$significant <- factor(res_sig$significant,
                             levels = c("Down-regulated", "Not selected", "Up-regulated"))

DEG <- res_sig[res_sig$significant != "Not selected", ]
DEG <- DEG[order(DEG$padj), ]
DEG_up <- DEG[DEG$significant == "Up-regulated", ]
DEG_down <- DEG[DEG$significant == "Down-regulated", ]

cat("Liczba DEG:", nrow(DEG), "\n")
cat("Liczba genów up-regulated:", nrow(DEG_up), "\n")
cat("Liczba genów down-regulated:", nrow(DEG_down), "\n")
table(res_sig$significant)
head(DEG)
```

Ta selekcja łączy wynik testu hipotezy o zerowym efekcie z filtrem oszacowanej wielkości zmiany. Nie jest równoważna formalnemu testowi hipotezy, że rzeczywisty efekt przekracza dwukrotność, ani nie gwarantuje osobnej kontroli FDR dla każdej listy wybranej dodatkowym filtrem.

### 7.4. Formalne testowanie minimalnej wielkości efektu (rozszerzenie)

Jeżeli hipoteza badawcza wymaga wykazania, że bezwzględna rzeczywista zmiana przekracza 1 na skali log2, można wykonać test z progiem bezpośrednio w DESeq2.

```r
res_threshold <- results(dds, contrast = c("dex", "trt", "untrt"),
                         alpha = padj_threshold,
                         lfcThreshold = log2FC_threshold,
                         altHypothesis = "greaterAbs")
summary(res_threshold)
cat("DEG w formalnym teście progu efektu:",
    sum(res_threshold$padj < padj_threshold, na.rm = TRUE), "\n")
```

Porównaj liczbę genów z punktem 7.3. Są to dwa różne pytania statystyczne. W dalszych etapach zachowujemy listy `DEG`, `DEG_up` i `DEG_down` z punktu 7.3, aby pozostawić porównywalność z tutorialem Pasilla.

## 8. Adnotacja genów

Identyfikatory Ensembl umożliwiają jednoznaczne powiązanie tabeli z macierzą ekspresji. Symbole HGNC i nazwy genów zwiększają czytelność wykresów oraz tabel. Do mapowania użyjemy lokalnego pakietu `org.Hs.eg.db`.

```r
# Usuwamy ewentualny sufiks wersji identyfikatora tylko do mapowania
# Oryginalny gene_id pozostaje bez zmian
res_tab$ensembl_id <- sub("\\.[0-9]+$", "", res_tab$gene_id)
annotation_db <- org.Hs.eg.db::org.Hs.eg.db
valid_keys <- intersect(unique(res_tab$ensembl_id),
                        AnnotationDbi::keys(annotation_db, keytype = "ENSEMBL"))

# Przy mapowaniu niejednoznacznym zapisujemy NA zamiast dowolnego symbolu
map_gene <- function(column) {
  mapped <- setNames(rep(NA_character_, length(valid_keys)), valid_keys)
  if (length(valid_keys) > 0) {
    mapped <- AnnotationDbi::mapIds(annotation_db, keys = valid_keys,
                                    keytype = "ENSEMBL", column = column,
                                    multiVals = "asNA")
  }
  unname(mapped[res_tab$ensembl_id])
}
res_tab$symbol <- map_gene("SYMBOL")
res_tab$gene_name <- map_gene("GENENAME")
res_tab$label <- ifelse(is.na(res_tab$symbol) | res_tab$symbol == "",
                        res_tab$gene_id, res_tab$symbol)

# Dodanie klasyfikacji, z zachowaniem wszystkich analizowanych genów
res_tab$significant <- as.character(res_sig$significant[match(res_tab$gene_id, res_sig$gene_id)])
res_tab$significant[is.na(res_tab$significant)] <- "Not classified"

# Odświeżenie tabel bez zmiany przyjętej selekcji
res_sig <- res_tab[res_tab$significant != "Not classified", ]
DEG <- res_sig[res_sig$significant != "Not selected", ]
DEG <- DEG[order(DEG$padj), ]
DEG_up <- DEG[DEG$significant == "Up-regulated", ]
DEG_down <- DEG[DEG$significant == "Down-regulated", ]

head(DEG[, c("gene_id", "symbol", "gene_name", "log2FoldChange", "padj")])
cat("Geny bez jednoznacznego symbolu:", sum(is.na(res_tab$symbol)), "\n")
```

Brak symbolu nie jest podstawą do usunięcia genu z wyników. Niektóre geny nie mają symbolu, inne mogły zostać wycofane z bazy lub nie mają jednoznacznego mapowania. W g:Profiler użyjemy bezpośrednio identyfikatorów Ensembl, bez wymogu wcześniejszego przypisania symbolu.

## 9. Wizualizacja wyników

### 9.1. Dispersion Plot

Dyspersja mówi nam, jak bardzo zliczenia danego genu różnią się między próbkami ponad zmienność oczekiwaną z samego losowego zliczania odczytów, po uwzględnieniu modelu eksperymentalnego. Dwa geny o podobnej średniej ekspresji mogą mieć zupełnie inną zmienność. W modelu ujemnym dwumianowym DESeq2 wariancja wynosi `mu + dispersion * mu^2`, gdzie `mu` jest oczekiwaną liczbą zliczeń. Im większa dyspersja, tym trudniej odróżnić efekt leczenia od naturalnej zmienności.

Jak czytać wykres `plotDispEsts()`?

- Oś X: średnia znormalizowanych zliczeń genu (skala logarytmiczna).
- Oś Y: dyspersja (skala logarytmiczna), a nie log2FC ani wartość p.
- Czarne punkty: wstępne oszacowania dyspersji poszczególnych genów.
- Czerwona linia: trend dyspersji zależny od średniej ekspresji, oszacowany na podstawie wielu genów.
- Niebieskie punkty: końcowe oszacowania dyspersji użyte w modelu, zwykle ustabilizowane w kierunku trendu.

Przy czterech parach próbek oszacowania dyspersji dla pojedynczych genów bywają niepewne. DESeq2 wykorzystuje informację z innych genów, aby uzyskać stabilniejsze oszacowania. Geny o wyjątkowo wysokiej dyspersji mogą pozostać bez tego rodzaju stabilizacji. Nie oczekujemy, że wszystkie punkty będą leżeć dokładnie na czerwonej linii. Wykres służy do diagnostyki dopasowania, nie do samodzielnego wybierania DEG ani automatycznego odrzucania genów.

```r
plotDispEsts(dds, main = "Dispersion estimates - airway")
```

### 9.2. MA Plot

Na osi X przedstawiona jest średnia znormalizowana ekspresja, na osi Y log2FoldChange. Standardowa funkcja `plotMA()` wyróżnia geny według `padj`; nie rozróżnia naszego dodatkowego kryterium wielkości efektu. Trójkąty na brzegu wykresu oznaczają wartości poza zakresem osi Y.

#### 9.2.1. Standardowy MA Plot – przed i po shrinkage

```r
# Porównanie efektów przed i po shrinkage na tych samych osiach
old_par <- par(mfrow = c(1, 2))
plotMA(res, alpha = padj_threshold, ylim = c(-5, 5), main = "Wald estimates")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
plotMA(res_shrunk, alpha = padj_threshold, ylim = c(-5, 5), main = "apeglm shrinkage")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
par(old_par)
```

#### 9.2.2. Własny MA Plot – cztery kategorie genów

Przygotowujemy wspólną klasyfikację dla MA i Volcano Plot. Oba wykresy publikacyjne korzystają z nieskurczonego `log2FoldChange` oraz `padj` z tego samego testu Walda, tak jak lista DEG z rozdziału 7. Brak `padj` oznacza brak podstaw do zaklasyfikowania genu; takie geny pozostają w pełnej tabeli, ale nie są prezentowane na wykresach czterokategorialnych.

| Kategoria | Kryterium | Kolor |
|---|---|---|
| Neither criterion | Oba warunki niespełnione | Szary |
| LFC only | `abs(log2FoldChange) > 1`, `padj >= 0.05` | Pomarańczowy |
| Adjusted p only | `abs(log2FoldChange) <= 1`, `padj < 0.05` | Niebieski |
| Both criteria (DEG) | `abs(log2FoldChange) > 1`, `padj < 0.05` | Czerwony |

Przy zmianie progów w rozdziale 6.4 należy ponownie wykonać selekcję DEG oraz kolejne etapy. Kolor czerwony na MA i Volcano oznacza spełnienie obu kryteriów, niezależnie od kierunku zmiany. Kierunek odczytujemy z osi log2FC.

```r
# Wspólna klasyfikacja genów – raz, dla obu wykresów
plot_levels <- c("Neither criterion", "LFC only", "Adjusted p only",
                 "Both criteria (DEG)")
plot_colors <- setNames(c("grey75", "#E69F00", "#0072B2", "#D73027"),
                       plot_levels)

lfc_ok <- abs(res_sig$log2FoldChange) > log2FC_threshold
padj_ok <- res_sig$padj < padj_threshold
res_sig$plot_class <- factor(ifelse(lfc_ok & padj_ok, plot_levels[4],
                                    ifelse(lfc_ok, plot_levels[2],
                                           ifelse(padj_ok, plot_levels[3], plot_levels[1]))),
                             levels = plot_levels)
res_tab$plot_class <- as.character(res_sig$plot_class[match(res_tab$gene_id, res_sig$gene_id)])
res_tab$plot_class[is.na(res_tab$plot_class)] <- "Not classified"
DEG <- res_sig[res_sig$plot_class == plot_levels[4], ]
DEG <- DEG[order(DEG$padj), ]
DEG_up <- DEG[DEG$significant == "Up-regulated", ]
DEG_down <- DEG[DEG$significant == "Down-regulated", ]
table(res_sig$plot_class)

# Trzy geny do oznaczenia: zmień symbole lub identyfikatory Ensembl
selected_genes <- c("CRISPLD2", "FKBP5", "DUSP1")
label_ids <- character()
for (g in selected_genes) {
  hits <- which(res_sig$gene_id == g | res_sig$ensembl_id == g |
                  (!is.na(res_sig$symbol) & res_sig$symbol == g))
  if (length(hits) == 1) {
    label_ids <- c(label_ids, res_sig$gene_id[hits])
  } else {
    message("Nie znaleziono jednoznacznego genu w tabeli do wykresów: ", g,
            ". W razie potrzeby podaj pełny identyfikator Ensembl.")
  }
}
label_ids <- unique(label_ids)
res_sig[res_sig$gene_id %in% label_ids,
        c("gene_id", "label", "log2FoldChange", "padj", "plot_class")]
```

Trzy symbole są propozycją do samodzielnej zmiany. Nie zastępujemy automatycznie brakujących genów innymi, aby etykiety pozostawały zgodne z wyborem użytkownika. Jeśli mapowanie symbolu jest niejednoznaczne, należy podać konkretny identyfikator Ensembl. Geny do etykiet nie muszą być DEG.

```r
ma_data <- res_sig[is.finite(res_sig$baseMean) & res_sig$baseMean > 0, ]
ma_data <- ma_data[order(ma_data$plot_class), ]
ma_labels <- ma_data[ma_data$gene_id %in% label_ids, ]

ma_plot <- ggplot(ma_data, aes(baseMean, log2FoldChange, color = plot_class)) +
  geom_point(alpha = 0.55, size = 1.2) +
  scale_x_log10() +
  scale_color_manual(values = plot_colors, drop = FALSE) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = c(-log2FC_threshold, log2FC_threshold),
             linetype = "dashed", color = "grey40") +
  geom_text_repel(data = ma_labels, aes(label = label), color = "black",
                  size = 3, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  labs(title = "MA plot: dexamethasone vs control",
       x = "Mean normalized counts (log10 scale)", y = "Log2 fold change",
       color = NULL) + theme_publication() +
  guides(color = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 3)))
print(ma_plot)
```

### 9.3. Transformacja VST po dopasowaniu modelu

```r
vsd <- vst(dds, blind = FALSE)
head(assay(vsd))
```

Tutaj korzystamy z trendu dyspersji oszacowanego przy uwzględnieniu projektu eksperymentu. Sama transformacja nadal nie odejmuje efektów `cell` ani `dex`. Dane VST są przeznaczone do wizualizacji, klastrowania i PCA, a nie do podstawowego testowania różnicowej ekspresji w DESeq2.

### 9.4. Volcano Plot

Volcano Plot przedstawia wielkość efektu na osi X i `-log10(padj)` na osi Y. Wysokie punkty mają małe skorygowane wartości p; punkty daleko od zera mają duży oszacowany efekt. Stosujemy te same cztery kategorie kolorów oraz te same trzy wybrane geny co na MA Plot. Linie przerywane wyznaczają progi selekcji.

#### 9.4.1. Pełny zakres wykresu

```r
volcano_data <- res_sig[order(res_sig$plot_class), ]
# Ochrona przed -log10(0) wskutek numerycznego zaokrąglenia
volcano_data$minus_log10_padj <- -log10(pmax(volcano_data$padj, .Machine$double.xmin))
label_data <- volcano_data[volcano_data$gene_id %in% label_ids, ]

volcano_plot <- ggplot(volcano_data, aes(log2FoldChange, minus_log10_padj,
                                         color = plot_class)) +
  geom_point(alpha = 0.55, size = 1.25) +
  scale_color_manual(values = plot_colors, drop = FALSE) +
  geom_vline(xintercept = c(-log2FC_threshold, log2FC_threshold),
             linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(padj_threshold),
             linetype = "dashed", color = "grey40") +
  geom_text_repel(data = label_data, aes(label = label), color = "black",
                  size = 3, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  labs(title = "Differential expression: dexamethasone vs control",
       x = "Log2 fold change", y = "-Log10 adjusted p-value", color = NULL) +
  theme_publication() +
  guides(color = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 3)))
print(volcano_plot)
```

#### 9.4.2. Wersja ograniczona do log2FC od −5 do 5 i −log10(padj) do 50

Wersja do publikacji, gdy pojedyncze ekstremalne wartości utrudniają odczytanie większości punktów. Żaden gen nie jest usuwany z powodu przekroczenia zakresu. Trójkąty skierowane w górę przy górnej krawędzi reprezentują wartości `-log10(padj) > 50`. Punkty przekraczające wyłącznie zakres X oznaczamy rombami przy odpowiedniej bocznej krawędzi, aby nie sugerować im sztucznie bardzo małego `padj`. Jeśli przekroczone są obie osie, punkt otrzymuje trójkąt przy górnym narożniku. Współrzędne w oryginalnej tabeli pozostają niezmienione.

```r
x_limit <- 5
y_limit <- 50
volcano_capped <- volcano_data
volcano_capped$outside_x <- abs(volcano_capped$log2FoldChange) > x_limit
volcano_capped$outside_y <- volcano_capped$minus_log10_padj > y_limit
volcano_capped$x_plot <- pmax(-x_limit, pmin(x_limit, volcano_capped$log2FoldChange))
volcano_capped$y_plot <- pmin(y_limit, volcano_capped$minus_log10_padj)
volcano_capped$point_type <- factor(
  ifelse(volcano_capped$outside_y, "Above Y limit",
         ifelse(volcano_capped$outside_x, "Beyond X limit", "Within limits")),
  levels = c("Within limits", "Beyond X limit", "Above Y limit"))
print(table(volcano_capped$point_type))

capped_labels <- volcano_capped[volcano_capped$gene_id %in% label_ids, ]
volcano_capped_plot <- ggplot(volcano_capped, aes(x_plot, y_plot, color = plot_class)) +
  geom_point(aes(shape = point_type), alpha = 0.65, size = 1.65) +
  scale_color_manual(values = plot_colors, drop = FALSE) +
  scale_shape_manual(values = c("Within limits" = 16, "Beyond X limit" = 18,
                                "Above Y limit" = 17), drop = FALSE) +
  geom_vline(xintercept = c(-log2FC_threshold, log2FC_threshold),
             linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(padj_threshold),
             linetype = "dashed", color = "grey40") +
  geom_text_repel(data = capped_labels, aes(label = label), color = "black",
                  size = 3, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  scale_x_continuous(breaks = seq(-5, 5, 1)) +
  scale_y_continuous(breaks = seq(0, 50, 10)) +
  coord_cartesian(xlim = c(-x_limit, x_limit), ylim = c(0, y_limit)) +
  labs(title = "Differential expression: restricted display",
       x = "Log2 fold change", y = "-Log10 adjusted p-value",
       color = NULL, shape = NULL,
       caption = "Boundary symbols indicate values outside the displayed range.") +
  theme_publication() +
  guides(color = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 3)))
print(volcano_capped_plot)
```

### 9.5. Heatmap genów

#### 9.5.1. Heatmap w stylu oficjalnego rnaseqGene

Najpierw odtwarzamy podejście z oficjalnego workflow: 20 genów o największej wariancji w danych VST, niezależnie od tego, czy zostały zaklasyfikowane jako DEG. Odejmujemy średnią każdego genu i pozwalamy algorytmowi klastrować zarówno geny, jak i próbki. Wartości są wycentrowane, ale nie dzielimy ich przez odchylenie standardowe.

```r
vst_mat <- assay(vsd)
row_var <- apply(vst_mat, 1, var)
top_var_ids <- head(order(row_var, decreasing = TRUE), 20)
mat_var <- vst_mat[top_var_ids, , drop = FALSE]
mat_var <- sweep(mat_var, 1, rowMeans(mat_var), FUN = "-")
annotation <- as.data.frame(colData(vsd)[, c("cell", "dex")])
heatmap_original <- pheatmap(mat_var, annotation_col = annotation,
                             main = "Top variable genes (centered VST)",
                             silent = TRUE)
grid::grid.newpage()
grid::grid.draw(heatmap_original$gtable)
```

#### 9.5.2. Heatmap publikacyjna – wybrane DEG, zielony–czarny–czerwony

Wybieramy maksymalnie 50 genów z najmniejszymi `padj` spośród DEG (`abs(log2FC) > 1` i `padj < 0.05`). Każdy gen standaryzujemy do z-score. Zielony oznacza względnie niską ekspresję, czarny średnią, czerwony względnie wysoką ekspresję danego genu. Skala jest symetryczna względem zera; barwy nie oznaczają bezpośrednio ujemnego i dodatniego log2FC. Próbki porządkujemy najpierw według warunku (wszystkie untreated, następnie wszystkie treated), a w obrębie grup według tej samej kolejności linii komórkowych. Nie klastrujemy kolumn, aby nie zmienić tej kolejności. Geny nadal podlegają klastrowaniu.

```r
heatmap_n_genes <- 50
# NULL = automatyczny wybór DEG; opcjonalnie wektor pełnych gene_id z DEG
heatmap_gene_ids <- NULL
gene_heatmap <- NULL
heatmap_matrix <- NULL
if (is.null(heatmap_gene_ids)) {
  top_ids <- head(DEG$gene_id, heatmap_n_genes)
} else {
  top_ids <- intersect(unique(heatmap_gene_ids), DEG$gene_id)
  if (length(top_ids) < length(unique(heatmap_gene_ids))) {
    message("Pominięto identyfikatory, których nie ma na liście DEG.")
  }
}
if (length(top_ids) >= 2) {
  mat <- vst_mat[top_ids, , drop = FALSE]
  # Usunięcie wierszy o zerowej wariancji przed standaryzacją
  mat <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]
  if (nrow(mat) >= 2) {
    mat_z <- t(scale(t(mat)))
    rn <- res_tab$label[match(rownames(mat_z), res_tab$gene_id)]
    # Zachowanie oryginalnych identyfikatorów w macierzy do eksportu
    ord <- order(vsd$dex, vsd$cell)
    heatmap_matrix <- mat_z[, ord, drop = FALSE]
    plot_mat <- heatmap_matrix
    rownames(plot_mat) <- make.unique(rn)
    z_lim <- max(abs(plot_mat))
    ann_colors <- list(dex = treatment_colors)
    gene_heatmap <- pheatmap(plot_mat,
                             annotation_col = annotation,
                             annotation_colors = ann_colors,
                             labels_col = paste(vsd$cell[ord], vsd$dex[ord], sep = " / "),
                             cluster_cols = FALSE,
                             gaps_col = sum(vsd$dex == "untrt"),
                             col = colorRampPalette(c("#00B050", "#000000", "#E31A1C"))(101),
                             breaks = seq(-z_lim, z_lim, length.out = 102),
                             main = "Top DEG - row z-scores",
                             fontsize_row = 7, angle_col = 45, silent = TRUE)
    grid::grid.newpage()
    grid::grid.draw(gene_heatmap$gtable)
  } else {
    message("Za mało genów o niezerowej wariancji do heatmapy.")
  }
} else {
  message("Za mało DEG do przygotowania heatmapy.")
}
```

Klastrowanie genów wybranych na podstawie wyników DE nie jest niezależnym dowodem na separację grup. Jest ilustracją wzorców zmian wcześniej zidentyfikowanych przez model statystyczny. Heatmapa top-variable ma inny cel niż heatmapa DEG: eksploruje zmienność bez selekcji na podstawie testu DE.

### 9.6. Counts Plot for Single Gene

Wybieramy najbardziej istotny gen z listy DEG. Trzy wizualizacje pokazują te same próbki w różnych formach: standardowy wykres DESeq2, wykres sparowany i wykres słupkowy z indywidualnymi obserwacjami. W razie potrzeby podmień `top_gene` na wybrany pełny identyfikator Ensembl z obiektu `dds`.

```r
counts_plot <- NULL
counts_barplot <- NULL
gene_summary <- NULL
if (nrow(DEG) > 0) {
  top_gene <- DEG$gene_id[1]
  top_label <- DEG$label[1]

  # 1. Standardowy wykres jak w oficjalnym tutorialu
  plotCounts(dds, gene = top_gene, intgroup = "dex")

  # 2. Wykres z parami biologicznymi (pseudocount 0.5 dla skali log)
  gene_counts <- plotCounts(dds, gene = top_gene,
                            intgroup = c("dex", "cell"), returnData = TRUE,
                            normalized = TRUE, pc = 0.5)
  counts_plot <- ggplot(gene_counts, aes(dex, count, color = cell, group = cell)) +
    geom_line(linewidth = 0.7) + geom_point(size = 3) +
    scale_y_log10() +
    labs(title = paste("Normalized counts:", top_label), subtitle = top_gene,
         x = "Treatment", y = "Normalized counts + 0.5 (log10 scale)",
         color = "Cell line") + theme_publication()
  print(counts_plot)

  # 3. Wykres słupkowy: średnia +/- SD i wszystkie 4 pomiary w każdej grupie
  # Do wykresu liniowego na osi Y używamy zliczeń bez pseudocount.
  gene_bar_data <- data.frame(sample = colnames(dds), cell = dds$cell,
                              dex = dds$dex,
                              count = as.numeric(counts(dds, normalized = TRUE)[top_gene, ]))
  gene_summary <- gene_bar_data %>%
    group_by(dex) %>%
    summarise(n = n(), mean_count = mean(count), sd_count = sd(count), .groups = "drop")
  print(gene_summary)
  counts_barplot <- ggplot(gene_summary, aes(dex, mean_count)) +
    geom_col(aes(fill = dex), width = 0.6, alpha = 0.7, color = "black") +
    geom_errorbar(aes(ymin = pmax(0, mean_count - sd_count),
                      ymax = mean_count + sd_count), width = 0.15) +
    geom_point(data = gene_bar_data, aes(x = dex, y = count, shape = cell),
               inherit.aes = FALSE, size = 3,
               position = position_jitter(width = 0.10, height = 0, seed = 42)) +
    scale_fill_manual(values = treatment_colors, guide = "none") +
    labs(title = paste("Normalized counts:", top_label), subtitle = top_gene,
         x = "Treatment", y = "Normalized counts (mean +/- SD)", shape = "Cell line",
         caption = "Points: biological samples; bars: mean; whiskers: SD.") +
    theme_publication()
  print(counts_barplot)
} else {
  message("Brak DEG - pominięto wykres pojedynczego genu.")
}
```

**Znaczenie dla publikacji:** RT-qPCR jest często stosowaną metodą niezależnego potwierdzenia wyników RNA-seq dla wybranych genów. Nie jest jednak uniwersalnym obowiązkiem każdego czasopisma ani automatycznie niezależną walidacją biologiczną: pomiar tych samych próbek inną techniką potwierdza zgodność metod, a nowe niezależne próbki dostarczają walidacji biologicznej. Wykres słupkowy powyżej przypomina sposób prezentacji wyników qPCR, ale pokazuje wyłącznie znormalizowane zliczenia RNA-seq – nie wartości Ct, ΔΔCt ani wyniki qPCR. SD opisuje rozrzut obserwacji w grupie, nie błąd estymacji efektu z modelu sparowanego. Dolna granica słupka błędu jest przycięta do zera, ponieważ zliczenia są nieujemne. Do wnioskowania o efekcie leczenia nadal służy model DESeq2, a nie osobny test na słupkach.

### 9.7. Wykres wybranego biologicznie genu (rozszerzenie)

W publikacji źródłowej analizowano m.in. gen `CRISPLD2`. Możemy sprawdzić, czy jest obecny w naszej tabeli i jakie oszacowanie efektu uzyskaliśmy. Nie wymuszamy jego obecności na liście DEG.

```r
res_tab[which(res_tab$symbol == "CRISPLD2"),
        c("gene_id", "symbol", "baseMean", "log2FoldChange", "log2FC_shrunk", "padj")]
```

## 10. Analiza funkcjonalna z gprofiler2

### 10.1. Wprowadzenie – Over-Representation Analysis (ORA)

Lista DEG nie mówi bezpośrednio, jakie funkcje biologiczne są związane z zaobserwowaną odpowiedzią. ORA sprawdza, czy geny przypisane do określonego terminu występują w naszej liście częściej, niż wynikałoby z przyjętego tła. g:Profiler wykorzystuje test hipergeometryczny i korektę wielokrotnego testowania.

W analizie wykorzystamy następujące źródła:

| Źródło | Zakres |
|---|---|
| GO:BP | Gene Ontology – proces biologiczny |
| GO:MF | Gene Ontology – funkcja molekularna |
| GO:CC | Gene Ontology – komponent komórkowy |
| KEGG | Szlaki molekularne i metaboliczne |
| REAC | Szlaki Reactome |

### 10.2. Przygotowanie list genów i tła statystycznego

Przygotujemy trzy listy: wszystkie DEG, geny up-regulated oraz down-regulated. Analiza kierunków oddzielnie zapobiega mieszaniu sygnałów o przeciwnych kierunkach, choć nadal nie dowodzi aktywacji ani inhibicji całego szlaku.

Tło powinno odzwierciedlać geny, które mogły zostać wybrane do listy DEG. W tym przykładzie są to geny po wstępnym filtrowaniu, dla których dostępne są `padj` i skończony efekt w podstawowym porównaniu. g:Profiler dodatkowo ograniczy efektywne tło zgodnie z mapowaniem i adnotacjami dla danego źródła.

```r
background_genes <- unique(res_sig$ensembl_id)
queries <- list(
  All_DEG = unique(DEG$ensembl_id),
  Up_regulated = unique(DEG_up$ensembl_id),
  Down_regulated = unique(DEG_down$ensembl_id)
)
queries <- queries[lengths(queries) > 0]

cat("Liczba genów w zadeklarowanym tle:", length(background_genes), "\n")
lengths(queries)
stopifnot(all(unlist(queries, use.names = FALSE) %in% background_genes))
```

Nie używamy wyłącznie genów posiadających symbol HGNC, ponieważ g:Profiler może rozpoznać ich identyfikatory Ensembl. Własne tło jest świadomym wyborem dotyczącym badanego eksperymentu. Przy innych regułach selekcji DEG konieczne może być zdefiniowanie innego uniwersum. ORA nie usuwa automatycznie obciążenia wynikającego np. z długości i poziomu ekspresji genów.

### 10.3. Uruchomienie analizy funkcjonalnej

```r
functional_sources <- c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC")
gost_res <- NULL

# Zapytanie do usługi internetowej g:Profiler
if (length(queries) > 0) {
  gost_res <- tryCatch(
    gprofiler2::gost(query = queries,
                     organism = "hsapiens",
                     ordered_query = FALSE,
                     multi_query = FALSE,
                     significant = TRUE,
                     user_threshold = 0.05,
                     correction_method = "g_SCS",
                     domain_scope = "custom_annotated",
                     custom_bg = background_genes,
                     sources = functional_sources,
                     evcodes = TRUE),
    error = function(e) {
      message("Błąd połączenia/analizy g:Profiler: ", conditionMessage(e))
      NULL
    }
  )
} else {
  message("Brak DEG do analizy funkcjonalnej.")
}

if (!is.null(gost_res)) {
  head(gost_res$result)
  str(gost_res$meta, max.level = 2)
} else {
  message("Nie uzyskano tabeli wzbogacenia. Sprawdź komunikaty usługi i liczebność list.")
}
```

`g_SCS` jest metodą korekty stosowaną przez g:Profiler; nie należy jej utożsamiać z korektą BH używaną w DESeq2. Każdą listę traktujemy jako odrębne zapytanie. Wyniki trzech list są zależne, dlatego nie deklarujemy wspólnej kontroli błędu dla wszystkich analiz łącznie. Ustawienie `custom_annotated` ogranicza uniwersum do genów z własnego tła posiadających odpowiednie adnotacje.

### 10.4. Interpretacja tabeli wyników

| Kolumna | Znaczenie |
|---|---|
| `query` | Nazwa listy genów przekazanej do analizy. |
| `source` | Baza adnotacji. |
| `term_id`, `term_name` | Identyfikator i nazwa terminu. |
| `p_value` | Wartość p po korekcie wielokrotnego testowania przez g:Profiler. |
| `term_size` | Liczba genów przypisanych do terminu w efektywnym uniwersum. |
| `query_size` | Efektywna liczba genów zapytania. |
| `intersection_size` | Liczba genów wspólnych dla zapytania i terminu. |
| `effective_domain_size` | Rozmiar efektywnego tła dla danego źródła. |
| `precision`, `recall` | Udział genów wspólnych odpowiednio w zapytaniu i terminie. |

```r
functional_table <- NULL
if (!is.null(gost_res) && nrow(gost_res$result) > 0) {
  functional_table <- gost_res$result
  functional_table$fold_enrichment <- with(functional_table,
    (intersection_size / query_size) / (term_size / effective_domain_size))
  functional_table <- functional_table[order(functional_table$query,
                                               functional_table$p_value), ]
  show_cols <- c("query", "source", "term_id", "term_name", "p_value",
                 "intersection_size", "query_size", "fold_enrichment")
  print(head(functional_table[, show_cols], 20))
}
```

Fold enrichment informuje, ile razy obserwowany udział genów terminu w zapytaniu przewyższa udział oczekiwany z tła. Należy go rozpatrywać wraz z liczebnością przecięcia i skorygowaną wartością p. Terminy GO często są hierarchicznie powiązane i częściowo redundantne. Kilka istotnych terminów nie musi oznaczać kilku niezależnych procesów biologicznych.

### 10.5. Standardowy wykres g:Profiler

```r
gost_static_plot <- NULL
if (!is.null(gost_res) && nrow(gost_res$result) > 0) {
  gost_plot <- gprofiler2::gostplot(gost_res, capped = TRUE, interactive = TRUE)
  print(gost_plot)
  # Wersja statyczna do publikacji i eksportu
  gost_static_plot <- gprofiler2::gostplot(gost_res, capped = TRUE, interactive = FALSE)
  print(gost_static_plot)
}
```

Wykres typu Manhattan grupuje terminy według źródeł adnotacji. W wersji interaktywnej można sprawdzać szczegóły pojedynczych terminów. `capped = TRUE` ogranicza zakres prezentowanych wartości na osi istotności.

### 10.6. Dot Plot – własna wizualizacja wyników

Wybieramy maksymalnie 12 terminów GO:BP dla każdego kierunku zmiany, sortując je według skorygowanego p. Wielkość punktu oznacza liczbę genów wspólnych, kolor istotność statystyczną, a położenie na osi X – fold enrichment. Oś Y jest tworzona oddzielnie dla każdego zapytania, aby identyczne nazwy terminów nie powodowały problemów z sortowaniem.

```r
functional_plot <- NULL
if (!is.null(functional_table)) {
  dot_data <- functional_table %>%
    filter(query %in% c("Up_regulated", "Down_regulated"), source == "GO:BP") %>%
    group_by(query) %>%
    slice_min(order_by = p_value, n = 12, with_ties = FALSE) %>%
    ungroup()

  if (nrow(dot_data) > 0) {
    dot_data$score <- -log10(pmax(dot_data$p_value, .Machine$double.xmin))
    dot_data$term_label <- paste0(dot_data$term_name, " (", dot_data$term_id, ")")
    dot_data$term_key <- paste(dot_data$term_label, dot_data$query, sep = "___")
    dot_data <- dot_data[order(dot_data$score), ]
    dot_data$term_key <- factor(dot_data$term_key, levels = unique(dot_data$term_key))

    functional_plot <- ggplot(dot_data, aes(fold_enrichment, term_key)) +
      geom_point(aes(size = intersection_size, color = score)) +
      scale_y_discrete(labels = function(x) {
        terms <- sub("___.*$", "", x)
        vapply(terms, function(z) paste(strwrap(z, width = 46), collapse = "\n"), character(1))
      }) +
      scale_color_gradient(low = "#4575B4", high = "#D73027") +
      facet_wrap(~ query, scales = "free_y", ncol = 1) +
      labs(title = "GO biological process enrichment",
           x = "Fold enrichment", y = NULL,
           size = "Genes", color = "-Log10 adjusted p") +
      theme_bw() + theme(legend.position = "right")
    print(functional_plot)
  } else {
    message("Brak istotnych terminów GO:BP dla oddzielnych kierunków zmian.")
  }
}
```

Jeśli jedna z list nie daje istotnych wyników, nie należy sztucznie zwiększać progu p tylko po to, aby uzyskać atrakcyjny wykres. Wynik może zależeć od liczebności listy, biologii eksperymentu, pokrycia adnotacjami i wyboru tła.

### 10.7. g:Profiler w przeglądarce internetowej

Tę samą analizę można wykonać bez R na stronie [g:GOSt](https://biit.cs.ut.ee/gprofiler/gost). Wklej identyfikatory Ensembl, wybierz *Homo sapiens*, ustaw własne tło z `background_genes`, te same źródła i metodę korekty. Eksportuj wyniki i porównaj je z wynikami uzyskanymi w R, pamiętając o zgodności wersji bazy i parametrów.

```r
# Listy do wykorzystania w przeglądarce
writeLines(background_genes, file.path(out_dir, "background_ensembl.txt"))
for (nm in names(queries)) {
  writeLines(queries[[nm]], file.path(out_dir, paste0(nm, "_ensembl.txt")))
}
```

### 10.8. Analiza uporządkowanej listy genów (rozszerzenie)

ORA zależy od arbitralnych progów wyboru DEG. g:Profiler oferuje również analizę uporządkowanej listy, która bada kolejne prefiksy rankingu i poszukuje wzbogacenia w jego początkowej części. Nie jest to identyczna metoda jak klasyczne GSEA oparte na statystyce biegnącej sumy i permutacjach.

W tym przykładzie wybieramy geny z dostępną statystyką Walda i `padj` oraz tworzymy dwa rankingi o przeciwnych kierunkach. Nie usuwamy genów na podstawie progów DEG; rankingi różnią się kolejnością, a nie zbiorem genów.

```r
# Rozszerzenie: uruchom, jeśli chcesz porównać podejścia
rank_tab <- res_sig[is.finite(res_sig$stat), ]
rank_up <- unique(rank_tab$ensembl_id[order(rank_tab$stat, decreasing = TRUE)])
rank_down <- unique(rank_tab$ensembl_id[order(rank_tab$stat, decreasing = FALSE)])

ranked_res <- NULL
if (length(rank_up) > 0) {
  ranked_res <- tryCatch(
    gprofiler2::gost(query = list(Positive_rank = rank_up, Negative_rank = rank_down),
                     organism = "hsapiens", ordered_query = TRUE,
                     multi_query = FALSE, significant = TRUE,
                     user_threshold = 0.05, correction_method = "g_SCS",
                     domain_scope = "custom_annotated",
                     custom_bg = unique(rank_tab$ensembl_id), sources = functional_sources),
    error = function(e) { message(conditionMessage(e)); NULL }
  )
}
if (!is.null(ranked_res)) {
  print(head(ranked_res$result))
  saveRDS(ranked_res, file.path(out_dir, "gprofiler_ranked.rds"))
}
```

Warto porównać, czy najważniejsze funkcje są widoczne zarówno w podejściu progowym, jak i uporządkowanym. Zgodność jest informacją pomocniczą, a nie niezależną walidacją wyników. Przy rozbudowanych rankingach zapytanie internetowe może trwać dłużej.

## 11. Analizy dodatkowe i dyskusja

### 11.1. Porównanie projektu sparowanego i uproszczonego

Wykonamy analizę pomocniczą z modelem `~ dex`, aby pokazać wpływ nieuwzględnienia różnic między liniami komórkowymi. Nie jest to alternatywna analiza, spośród której wybieramy model dający więcej DEG; model sparowany jest uzasadniony projektem eksperymentu.

```r
# Rozszerzenie: dodatkowe dopasowanie modelu
dds_simple <- dds_input
design(dds_simple) <- ~ dex
dds_simple <- DESeq(dds_simple)
res_simple <- results(dds_simple, contrast = c("dex", "trt", "untrt"),
                      alpha = padj_threshold)

select_ids <- function(x) {
  rownames(x)[which(!is.na(x$padj) & is.finite(x$log2FoldChange) &
                     x$padj < padj_threshold & abs(x$log2FoldChange) > log2FC_threshold)]
}
ids_simple <- select_ids(res_simple)
ids_paired <- DEG$gene_id

model_comparison <- data.frame(
  category = c("Paired model", "Simple model", "Shared", "Paired only", "Simple only"),
  n = c(length(ids_paired), length(ids_simple),
        length(intersect(ids_paired, ids_simple)),
        length(setdiff(ids_paired, ids_simple)),
        length(setdiff(ids_simple, ids_paired)))
)
model_comparison

compare_tab <- data.frame(
  gene_id = rownames(res),
  lfc_paired = res$log2FoldChange,
  lfc_simple = res_simple$log2FoldChange[match(rownames(res), rownames(res_simple))],
  se_paired = res$lfcSE,
  se_simple = res_simple$lfcSE[match(rownames(res), rownames(res_simple))]
)
compare_plot <- ggplot(compare_tab, aes(lfc_paired, lfc_simple)) +
  geom_point(alpha = 0.25, size = 1, na.rm = TRUE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Log2FC: paired model", y = "Log2FC: simple model",
       title = "Effect of experimental design") + coord_equal() + theme_bw()
print(compare_plot)
write.csv(model_comparison, file.path(out_dir, "model_comparison.csv"), row.names = FALSE)
```

Porównaj nie tylko liczbę DEG, ale również błędy standardowe. W zrównoważonym eksperymencie oszacowania efektu mogą być zbliżone, natomiast uwzględnienie dawcy może poprawić precyzję. Nie gwarantuje to zwiększenia liczby DEG dla każdego zbioru danych.

### 11.2. Wpływ progów selekcji

```r
# Porównanie progów na tej samej tabeli wyników (alpha = 0.05)
threshold_grid <- expand.grid(padj = c(0.01, 0.05), abs_log2FC = c(0, 0.5, 1, 1.5, 2))
threshold_grid$n_DEG <- mapply(function(p, lfc) {
  sum(res_sig$padj < p & abs(res_sig$log2FoldChange) > lfc)
}, threshold_grid$padj, threshold_grid$abs_log2FC)
threshold_grid

threshold_plot <- ggplot(threshold_grid, aes(abs_log2FC, n_DEG,
                                               color = factor(padj))) +
  geom_line() + geom_point(size = 3) +
  labs(x = "Absolute log2FC threshold", y = "Number of selected genes",
       color = "Adjusted p threshold") + theme_bw()
print(threshold_plot)
```

Jest to analiza wrażliwości wykorzystująca ustaloną tabelę wyników, a nie ponowne dopasowanie independent filtering dla każdego `alpha`. Jeżeli głównym progiem badania ma być inny poziom FDR, należy jawnie zmienić `alpha` w `results()` i ponownie rozważyć uniwersum ORA.

### 11.3. Pytania do dyskusji

1. Dlaczego nie normalizujemy zliczeń do TPM przed uruchomieniem DESeq2?
2. Co oznacza współczynnik `dex_trt_vs_untrt` i dlaczego uwzględniamy `cell`?
3. Czy widoczna separacja próbek na PCA dowodzi istotności różnicowej ekspresji?
4. Dlaczego gen może mieć niewielkie `pvalue`, ale brak `padj`?
5. Czym różnią się wyniki selekcji `padj` + LFC i formalnego testu `lfcThreshold`?
6. Jak zmienia się MA Plot po zastosowaniu `apeglm`?
7. Dlaczego w analizie ORA ważne jest tło i czy wszystkie geny genomu są właściwym tłem?
8. Czy nadreprezentacja genów szlaku oznacza, że szlak jest aktywowany? Jakich dodatkowych danych potrzebowalibyśmy, aby to wykazać?
9. Czy zmiana ilości RNA genu pozwala wnioskować o zmianach ilości białka lub splicingu?

## 12. Eksport wyników i odtwarzalność

### 12.1. Eksport tabel

```r
# Tabele podsumowujące do publikacji (anglojęzyczne nagłówki)
sample_metadata <- data.frame(sample = rownames(coldata), coldata, check.names = FALSE)
write.csv(sample_metadata, file.path(out_dir, "sample_metadata.csv"), row.names = FALSE)
deg_summary <- data.frame(category = c("Input genes", "After pre-filtering",
                                       "Genes with available padj and finite LFC",
                                       "DEG", "Up-regulated", "Down-regulated"),
                          n = c(n_genes_original, nrow(dds), nrow(res_sig),
                                nrow(DEG), nrow(DEG_up), nrow(DEG_down)))
write.csv(deg_summary, file.path(out_dir, "DEG_summary.csv"), row.names = FALSE)
top_deg_table <- rbind(head(DEG_up, 10), head(DEG_down, 10))
write.csv(top_deg_table, file.path(out_dir, "top_DEG.csv"), row.names = FALSE)
if (!is.null(gene_summary)) {
  write.csv(gene_summary, file.path(out_dir, "single_gene_summary.csv"), row.names = FALSE)
}
if (!is.null(heatmap_matrix)) {
  write.csv(data.frame(gene_id = rownames(heatmap_matrix), heatmap_matrix,
                       check.names = FALSE),
            file.path(out_dir, "heatmap_DEG_zscores.csv"), row.names = FALSE)
}
write.csv(sample_qc, file.path(out_dir, "sample_QC.csv"), row.names = FALSE)
write.csv(normalization_tab, file.path(out_dir, "size_factors.csv"), row.names = FALSE)
write.csv(na_summary, file.path(out_dir, "missing_values_summary.csv"), row.names = FALSE)
write.csv(res_tab[order(res_tab$padj, na.last = TRUE), ],
          file.path(out_dir, "DESeq2_all_results.csv"), row.names = FALSE)
write.csv(DEG, file.path(out_dir, "DEG_all.csv"), row.names = FALSE)
write.csv(DEG_up, file.path(out_dir, "DEG_up.csv"), row.names = FALSE)
write.csv(DEG_down, file.path(out_dir, "DEG_down.csv"), row.names = FALSE)
write.csv(data.frame(gene_id = rownames(norm_counts), norm_counts, check.names = FALSE),
          file.path(out_dir, "normalized_counts.csv"), row.names = FALSE)

# Eksport wyników ORA, w tym pełnych metadanych i ewentualnych list genów
if (!is.null(gost_res)) {
  saveRDS(gost_res, file.path(out_dir, "gprofiler_full.rds"))
  if (!is.null(functional_table)) {
    export_table <- functional_table
    # CSV nie obsługuje kolumn listowych; zamieniamy je na tekst
    for (nm in names(export_table)) {
      if (is.list(export_table[[nm]])) {
        export_table[[nm]] <- vapply(export_table[[nm]], function(x) {
          paste(unlist(x), collapse = ";")
        }, character(1))
      }
    }
    write.csv(export_table, file.path(out_dir, "gprofiler_ORA.csv"), row.names = FALSE)
  }
  capture.output(str(gost_res$meta), file = file.path(out_dir, "gprofiler_metadata.txt"))
}
```

### 12.2. Eksport wykresów do publikacji

PDF i SVG zachowują grafikę wektorową; PNG w rozdzielczości 600 dpi może być użyteczny w prezentacjach i materiałach dydaktycznych. Ustawiaj rozmiar i proporcje zgodnie z wymaganiami czasopisma.

```r
# Funkcja zapisująca wykres ggplot w trzech formatach
save_figure <- function(plot, name, width = 7, height = 5) {
  if (!is.null(plot)) {
    ggsave(file.path(out_dir, paste0(name, ".pdf")), plot = plot,
           width = width, height = height, units = "in")
    ggsave(file.path(out_dir, paste0(name, ".svg")), plot = plot,
           device = svglite::svglite, width = width, height = height, units = "in")
    ggsave(file.path(out_dir, paste0(name, ".png")), plot = plot,
           width = width, height = height, units = "in", dpi = 600)
  }
}
save_figure(library_plot, "library_sizes")
save_figure(pca_plot, "PCA")
save_figure(ma_plot, "MA_publication", width = 8, height = 6)
save_figure(volcano_plot, "volcano", width = 8, height = 6)
save_figure(volcano_capped_plot, "volcano_restricted", width = 9, height = 7)
save_figure(counts_barplot, "single_gene_barplot", width = 6, height = 5)
save_figure(gost_static_plot, "gprofiler_Manhattan", width = 12, height = 8)
save_figure(counts_plot, "single_gene_counts")
save_figure(functional_plot, "GO_BP_dotplot", width = 10, height = 12)

# Eksport heatmap (obiekty grid/gtable)
save_figure(sample_heatmap$gtable, "sample_distances", width = 8, height = 7)
save_figure(heatmap_original$gtable, "top_variable_genes_heatmap", width = 8, height = 8)
if (!is.null(gene_heatmap)) {
  save_figure(gene_heatmap$gtable, "top_DEG_heatmap", width = 8, height = 12)
}

# Wykresy bazowe R zapisujemy na urządzeniu graficznym
pdf(file.path(out_dir, "dispersion.pdf"), width = 7, height = 5)
plotDispEsts(dds, main = "Dispersion estimates - airway")
dev.off()

pdf(file.path(out_dir, "MA_comparison.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
plotMA(res, alpha = padj_threshold, ylim = c(-5, 5), main = "Wald estimates")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
plotMA(res_shrunk, alpha = padj_threshold, ylim = c(-5, 5), main = "apeglm shrinkage")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
dev.off()

if (nrow(DEG) > 0) {
  pdf(file.path(out_dir, "single_gene_counts_standard.pdf"), width = 6, height = 5)
  plotCounts(dds, gene = top_gene, intgroup = "dex")
  dev.off()
}
```

### 12.3. Zapis obiektów R, parametrów i wersji oprogramowania

```r
saveRDS(dds, file.path(out_dir, "dds.rds"))
saveRDS(res, file.path(out_dir, "DESeq2_results.rds"))
saveRDS(res_shrunk, file.path(out_dir, "DESeq2_shrunk_results.rds"))
saveRDS(vsd, file.path(out_dir, "vst.rds"))

parameters <- list(
  dataset = "airway", design = deparse(design(dds)),
  contrast = c("dex", "trt", "untrt"),
  min_count = 10, min_samples = as.integer(min_samples),
  alpha = padj_threshold, abs_log2FC = log2FC_threshold,
  DEG_rule = "padj < alpha and abs(unshrunk log2FoldChange) > abs_log2FC",
  selected_genes = selected_genes, label_gene_ids = label_ids,
  heatmap_n_genes = heatmap_n_genes, heatmap_gene_ids = top_ids,
  volcano_limits = c(x = x_limit, y = y_limit), figure_dpi = 600,
  shrinkage = "apeglm", organism = "hsapiens",
  enrichment_sources = functional_sources, enrichment_correction = "g_SCS",
  enrichment_domain = "custom_annotated",
  analysis_date = as.character(Sys.Date())
)
saveRDS(parameters, file.path(out_dir, "analysis_parameters.rds"))
capture.output(dput(parameters), file = file.path(out_dir, "analysis_parameters.txt"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))

# Dodatkowo wersje pakietów używanych przez ::
pkgs <- unique(c(bioc_packages, cran_packages))
write.csv(data.frame(package = pkgs,
                     version = vapply(pkgs, function(x) as.character(packageVersion(x)), character(1))),
          file.path(out_dir, "package_versions.csv"), row.names = FALSE)

sessionInfo()
list.files(out_dir)
```

Zapis `sessionInfo()` i wersji pakietów pozwala udokumentować środowisko, lecz sam nie gwarantuje identycznego odtworzenia wyników. g:Profiler korzysta z aktualizowanej zewnętrznej bazy adnotacji, dlatego zapisujemy pełne metadane i obiekt wynikowy; do ścisłej reprodukcji potrzebna może być odpowiednia wersja archiwalna usługi oraz odtworzenie środowiska R.

## 13. Podsumowanie

W ramach tutorialu wykonaliśmy pełną analizę na poziomie genów, począwszy od macierzy surowych zliczeń. Uwzględniliśmy cztery pary biologiczne w modelu `~ cell + dex`, zastosowaliśmy normalizację i estymację dyspersji, przeprowadziliśmy testowanie różnicowej ekspresji z korektą wielokrotnego testowania, dodaliśmy adnotację genów ludzkich i wykonaliśmy analizę funkcjonalną z własnym tłem. Przygotowaliśmy wizualizacje diagnostyczne i publikacyjne oraz zapisaliśmy parametry analizy.

Najważniejsze jest rozróżnienie między oszacowaniem efektu, istotnością statystyczną i interpretacją biologiczną. Wyniki DEG i wzbogacenia funkcjonalnego wskazują związki warte dalszego badania, ale nie są same w sobie dowodem mechanizmu molekularnego, aktywności białek ani regulacji splicingu. Liczby DEG, wartości p, wykresy i terminy funkcjonalne należy odczytać z własnego uruchomienia kodu. Tutorial nie podaje niezweryfikowanych liczbowych wyników.

## 14. Literatura i materiały źródłowe

- Himes BE et al. (2014). RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells. *PLoS ONE* 9(6): e99625. [DOI: 10.1371/journal.pone.0099625](https://doi.org/10.1371/journal.pone.0099625).
- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [DOI: 10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8).
- Love MI, Anders S, Kim V, Huber W. [RNA-seq workflow: gene-level exploratory analysis and differential expression](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html). Bioconductor.
- Love MI, Anders S, Huber W. [Analyzing RNA-seq data with DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html). Bioconductor.
- [Pakiet airway – Bioconductor](https://bioconductor.org/packages/release/data/experiment/html/airway.html).
- Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084–2092. [DOI: 10.1093/bioinformatics/bty895](https://doi.org/10.1093/bioinformatics/bty895).
- [gprofiler2 – dokumentacja pakietu R](https://cran.r-project.org/package=gprofiler2) oraz [dokumentacja g:Profiler](https://biit.cs.ut.ee/gprofiler/page/docs).
- [Gene Expression Omnibus: GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).

---

*DESeq2-tutorial · Materiały dydaktyczne · Analiza danych airway*
