# Instalacja i rozwój repozytorium

## 1. Dodanie plików do istniejącego repozytorium

Paczka jest nakładką na `prodakt/DESeq2-tutorial`, a nie zastępczą kopią całego repozytorium. Nie zawiera trzech dotychczasowych plików (`README.md`, `DESeq2 Tutorial.R`, `DESeq2 zadanie.R`), aby ich nie nadpisać. Pozostaw je w katalogu głównym. Wszystkie nowe pliki są dodatkami względem pierwotnego repozytorium. To wydanie zastępuje wcześniejszą paczkę startową: jeżeli została już rozpakowana lokalnie, usuń z niej stary główny `styles.css` i stare pliki `.qmd` z katalogów merytorycznych (nie usuwaj własnych zmian).

Najbezpieczniej użyć GitHub Desktop lub Git w terminalu:

1. Sklonuj istniejące repozytorium, jeśli nie masz go lokalnie.
2. Rozpakuj ZIP. Skopiuj **zawartość** rozpakowanego katalogu do katalogu repozytorium (włącznie z ukrytym `.github/` oraz `.gitignore`). Nie kopiuj dodatkowego katalogu nadrzędnego ani nie usuwaj istniejących plików.
3. W GitHub Desktop sprawdź zakładkę Changes. Zmiany powinny być dodatkami, bez usunięć oryginalnych materiałów. Commit, następnie Push origin. Alternatywnie użyj poleceń poniżej w katalogu repozytorium.

```bash
git status --short
git add .
git diff --cached --stat
git commit -m "Add modular DESeq2 teaching website and Sapienza seminar"
git push origin main
```

Możesz również użyć GitHub → Add file → Upload files po rozpakowaniu ZIP. Upewnij się jednak, że ukryty katalog `.github/workflows/` i `.gitignore` zostały dodane; upload przez przeglądarkę może je pominąć. Nie przesyłaj samego ZIP-a jako pliku.

## 2. Uruchomienie GitHub Pages

- Repozytorium → Settings → Pages → Build and deployment → Source: **GitHub Actions**.
- Repozytorium → Actions → **Publish Quarto website** → Run workflow (branch main), jeśli automatyczny przebieg nie wystartował lub odbył się przed konfiguracją Pages.
- Po pomyślnym wdrożeniu strona powinna być dostępna pod `https://prodakt.github.io/DESeq2-tutorial/`.
- Adres dla studentów: `https://prodakt.github.io/DESeq2-tutorial/pages/sapienza-2026.html`.

Konfiguracja wykorzystuje bezpośrednią publikację artefaktu Pages przez GitHub Actions; nie trzeba tworzyć brancha gh-pages ani folderu docs. Workflow uruchamia się po pushu na main i ręcznie. Na etapie szkieletu kod R jest wyświetlany, a nie wykonywany podczas renderowania witryny. Nie ma potrzeby instalacji R na runnerze.

## 3. Edytowanie strony

Zainstaluj Quarto CLI (https://quarto.org/docs/get-started/), a następnie w terminalu w katalogu repozytorium:

```bash
quarto preview
quarto render
```

Edytuj właściwe materiały Markdown (`.md`) w katalogach merytorycznych. Pliki `.qmd` w `pages/` włączają te materiały poleceniem `include`; nie kopiuj ich treści ręcznie. Strona główna to `index.qmd`, nawigację zmienisz w `_quarto.yml`, wygląd w `pages/styles.css`, a grafiki strony umieść w `pages/images/`. Renderowane są wyłącznie `index.qmd` oraz `pages/*.qmd`. W przypadku dodania nowego katalogu ze skryptami do pobrania sprawdź też sekcję `project.resources`.

## 4. README i polskie materiały

Na razie `README.md` jest oryginalnym polskim tutorialem, a `README_EN.md` nową angielską stroną informacyjną repozytorium. Strona GitHub Pages ma odrębną stronę główną `index.qmd`.

Jeżeli później chcesz, aby angielski README wyświetlał się domyślnie na GitHubie, najpierw zachowaj oryginał jako `README_PL.md`, następnie zmień nazwę `README_EN.md` na `README.md`. Zaktualizuj w nowym README oraz w `tutorials/pasilla/README.md` link do polskiego README na `README_PL.md`. Skrypty zachowaj pod dotychczasowymi nazwami, aby nie zepsuć istniejących linków.

## 5. Co jest gotowe, a co wymaga pracy

- Struktura modułowa, wstępna treść i konfiguracja strony są przygotowane.
- Seminarium ma ustalony tytuł, opis, dwa bloki po 2 godziny i instrukcje przygotowania; termin szczegółowy i sala nie są określone.
- Dataset `airway` jest propozycją roboczą zgodną z oficjalnym rnaseqGene. Skrypt pobiera dane przez zainstalowany pakiet Bioconductor i eksportuje macierz zliczeń oraz metadane. ZIP nie zawiera pobranej macierzy ani wyników.
- Skrypty R i tutoriale to wersje startowe. Należy je uruchomić, zweryfikować wyniki oraz ustalić końcowe wymagania pakietów przed wysłaniem studentom.
- Nie nadano licencji bez decyzji autora. Nie skopiowano pełnej treści zewnętrznych tutoriali.

Dokumentacja: https://quarto.org/docs/websites/ ; https://docs.github.com/en/pages/getting-started-with-github-pages/using-custom-workflows-with-github-pages
