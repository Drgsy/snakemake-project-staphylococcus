### *Własne komentarze i wyjaśnienia co do przebiegu działania potoku znajdują się w plikach snakemake/Snakefile i nextflow/main.nf*

# MLST gronkowców — potok w Snakemake i Nextflow

Potok wyznacza typ sekwencyjny MLST (*Multilocus Sequence Typing*) dla
zestawu genomów *Staphylococcus aureus* i buduje drzewo filogenetyczne
(neighbour-joining) dla wykrytych typów sekwencyjnych (ST).

Repozytorium zawiera dwie wersje potoku: w Snakemake (`snakemake/`)
i w Nextflow (`nextflow/`). Obie korzystają z tych samych danych, skryptów
i środowisk conda.

## Cel

MLST rozróżnia szczepy **w obrębie jednego gatunku**. Wykorzystuje
fragmenty 7 genów metabolizmu podstawowego (*housekeeping genes*):

1. Każdy unikalny wariant sekwencji genu dostaje numer allelu.
2. Kombinacja 7 numerów alleli tworzy profil alleliczny.
3. Profil ma przypisany numer **ST**, np. ST-5 czy ST-398.

Izolaty z tym samym ST najpewniej należą do tego samego klonu. Pozwala to
śledzić linie epidemiczne, np. szpitalne MRSA ST-22 czy odzwierzęce ST-398.

Potok robi MLST *in silico*: zamiast PCR i sekwencjonowania 7 genów
wycina je z gotowych złożeń genomów za pomocą BLAST.

## Struktura repozytorium

```
.
├── snakemake/
│   ├── Snakefile            # potok Snakemake
│   └── config.yml           # jego ustawienia
├── nextflow/
│   ├── main.nf              # potok Nextflow
│   ├── nextflow.config      # jego ustawienia
│   └── bin -> ../bin        # symlink: Nextflow dodaje <katalog main.nf>/bin do PATH
├── bin/                     # wspólne skrypty: filter.py, mlst.py, unique.py, tree.py
├── envs/                    # środowiska conda
├── input/                   # zapytania i bazy MLST
├── genomes_test/            # 10 genomów do szybkiego testu
├── genomes_all/             # 100 genomów do pełnej analizy
└── results/                 # wyniki (tworzone przy uruchomieniu, poza gitem)
    ├── snakemake/
    └── nextflow/
```

Oba potoki uruchamia się **z katalogu głównego repozytorium**.

## Dane wejściowe

| ścieżka | zawartość |
|---|---|
| `genomes_all/` | 100 złożeń genomów (`{asmid}.fna.gz`), po jednym pliku na izolat. 82 to *S. aureus*, 18 to inne gronkowce, które działają jak kontrola negatywna. |
| `genomes_test/` | 10 genomów *S. aureus* do szybkiego testowania potoku (zestaw domyślny) |
| `input/queries/` | 7 sekwencji zapytań (`{seqid}.fna`), po jednej na gen MLST: allel nr 1 genów arcC, aroE, glpF, gmk, pta, tpi i yqiL (402–516 bp) |
| `input/alleles.fna` | baza znanych alleli z PubMLST, 8297 sekwencji nazwanych `gen_numer` |
| `input/bigsdb.tsv` | baza profili MLST, ok. 10,6 tys. wierszy: `ST` + 7 numerów alleli |

`asmid` to numer dostępowy złożenia w NCBI (np. `GCA_000009645.1`),
a `seqid` to nazwa genu MLST.

## Przebieg potoku

```
genom (.fna.gz) ─┐
                 ├─ blastn ─ filter ─┐
gen (.fna) ──────┘                   │
                          merge_flt ◄┘        1 plik na genom
                              │
                            mlst              ST dla genomu
                              │
                         merge_mlst           wszystkie genomy w 1 tabeli
                            │    │
                        unique   │            1 sekwencja na ST
                            │    │
                           tree ◄┘            drzewo NJ + wizualizacja
```

| krok | co robi |
|---|---|
| `blastn` | Szuka genów (query) w genomie (subject). Genom jest rozpakowywany strumieniowo (`gunzip -c` → `blastn -subject -`). |
| `filter` | Zostawia trafienia z 100% pokryciem zapytania i długością alignmentu równą długości zapytania (alignment bez przerw). Dodaje kolumnę `asmid`. |
| `merge_flt` | Scala 7 przefiltrowanych plików jednego genomu. |
| `mlst` | Zamienia sekwencje na numery alleli (szuka identycznej sekwencji w `alleles.fna`), a profil na ST (`bigsdb.tsv`). Gdy brakuje locus, allel jest nieznany albo profil nie jest jednoznaczny, wpisuje ST = −1. Skleja 7 sekwencji w jedną (`mergedseq`). |
| `merge_mlst` | Scala wyniki MLST wszystkich genomów. |
| `unique` | Odrzuca ST = −1 i zostawia jedną sekwencję na każdy ST. Wynik zapisuje jako FASTA. |
| `tree` | Liczy macierz odległości (identity), buduje drzewo neighbour-joining (Biopython) i rysuje je (toytree) razem z liczbą izolatów w każdym ST. |

### Czym różnią się obie implementacje

- **Podział pracy na zadania.** W Snakemake `blastn` i `filter` mają dwa
  wildcardy (`{asmid}`, `{seqid}`), więc jedno zadanie to para genom × gen
  (dla 100 genomów: 700 zadań na regułę), a 7 wyników genomu scala dopiero
  `merge_flt`. W Nextflow 7 zapytań jest sklejanych w jeden multi-FASTA
  i jedno zadanie `blastn` przeszukuje cały genom naraz (100 zadań). Wynik
  ma kolumnę `qseqid`, więc kroku `merge_flt` nie potrzeba.
- **Skąd potok wie, co liczyć.** Snakemake zaczyna od plików końcowych
  (reguła `all`) i z wzorców nazw wylicza, co trzeba zrobić; wartości
  wildcardów odczytuje z nazw plików przez `glob_wildcards`. Nextflow
  idzie w przód: genomy płyną kanałem jako rekordy `(asmid, plik)`,
  a parametry wspólne dla wszystkich zadań (kolumny, `evalue`, `qcovs`,
  zapytania, bazy) są kanałami wartości.
- **Wyniki pośrednie.** Snakemake zapisuje każdy krok w
  `results/snakemake/<reguła>/` i logi w `results/snakemake/log/<reguła>/`.
  Nextflow trzyma pliki pośrednie w `work/`, a do `results/nextflow/`
  publikuje tylko wyniki końcowe (jako symlinki do `work/`) i raporty
  (`reports/report.html`, `reports/timeline.html`).

Pozostałe uwagi:

- Filtr wymagający alignmentu bez przerw sprawia, że sekwencje danego genu
  mają we wszystkich genomach tę samą długość. Dzięki temu sklejone
  sekwencje są od razu przyrównane i przed budową drzewa nie trzeba
  uruchamiać osobnego alignera.
- Skrypty w `bin/` mają shebang `#!/usr/bin/env python` i prawo do
  wykonywania. Dlatego uruchamiają się Pythonem ze środowiska conda
  podanego w regule lub procesie.

## Środowiska

| plik | do czego |
|---|---|
| `envs/powb-snake.yml` | Snakemake 9.27, czyli środowisko, z którego uruchamia się wersję Snakemake |
| `envs/powb-nextflow.yml` | Nextflow (≥ 25.10) + Java, czyli środowisko, z którego uruchamia się wersję Nextflow |
| `envs/powb-blast.yml` | BLAST+ 2.17 (krok `blastn`) |
| `envs/powb-python.yml` | Python 3.15, polars, biopython, toytree (pozostałe kroki) |

Środowiska `powb-blast` i `powb-python` tworzy automatycznie sam potok:
Snakemake w `.snakemake/conda/`, Nextflow w `work/conda/`.

Zamiast conda krok `blastn` może korzystać z obrazu apptainera
`images/powb-blast.sif` (patrz niżej). Obrazu nie ma w repozytorium —
trzeba go tam umieścić samodzielnie. Apptainer działa tylko na Linuksie.

## Uruchomienie — Snakemake

**1. Utwórz środowisko** (wystarczy raz):

```bash
mamba env create -f envs/powb-snake.yml     # lub: conda env create -f ...
mamba activate powb-snake
```

**2. Uruchom potok** z katalogu głównego repozytorium:

```bash
snakemake -s snakemake/Snakefile -n --sdm conda          # dry-run: pokazuje, co zostanie wykonane
snakemake -s snakemake/Snakefile --sdm conda -c 8        # uruchomienie na 8 rdzeniach
```

Opcję `--sdm conda` podawaj **zawsze**, także przy dry-runie. Bez niej
Snakemake uznaje, że zmieniło się środowisko, i chce przeliczyć wszystko
od nowa.

**Ustawienia** są w `snakemake/config.yml`. Każde można nadpisać
przy uruchomieniu przez `--config`:

| klucz | domyślnie | znaczenie |
|---|---|---|
| `genomesdir` | `genomes_test` | katalog z genomami (`genomes_test` albo `genomes_all`) |
| `queriesdir` | `input/queries` | katalog z zapytaniami |
| `allelesdb` | `input/alleles.fna` | baza alleli |
| `mlstdb` | `input/bigsdb.tsv` | baza profili MLST |
| `evalue` | `0.01` | próg e-value dla blastn |
| `qcovs` | `100` | minimalne pokrycie zapytania (%) |
| `apptainer` | `false` | `true` = blastn z obrazu apptainera |
| `blast_sif` | `images/powb-blast.sif` | ścieżka do obrazu |

```bash
# pełny zestaw 100 genomów
snakemake -s snakemake/Snakefile --sdm conda -c 8 --config genomesdir=genomes_all

# blastn z apptainera (pozostałe kroki dalej z conda, dlatego oba tryby)
snakemake -s snakemake/Snakefile --sdm conda apptainer -c 8 --config apptainer=true
```

Pierwsze uruchomienie trwa dłużej, bo tworzy środowiska conda. Potem pełny
zestaw (1604 zadania) liczy się w ok. 1,5–2 minuty.

## Uruchomienie — Nextflow

**1. Utwórz środowisko** (wystarczy raz):

```bash
mamba env create -f envs/powb-nextflow.yml
mamba activate powb-nextflow
```

**2. Uruchom potok** z katalogu głównego repozytorium:

```bash
nextflow run nextflow/main.nf
```

Dodanie `-resume` wykorzystuje wyniki z poprzedniego uruchomienia
i liczy tylko to, co się zmieniło.

**Ustawienia** są w bloku `params` w `nextflow/nextflow.config`. Każde
można nadpisać przy uruchomieniu przez `--nazwa wartość`:

| parametr | domyślnie | znaczenie |
|---|---|---|
| `genomesDir` | `genomes_test` | katalog z genomami (`genomes_test` albo `genomes_all`) |
| `queriesDir` | `input/queries` | katalog z zapytaniami |
| `allelesdb` | `input/alleles.fna` | baza alleli |
| `mlstdb` | `input/bigsdb.tsv` | baza profili MLST |
| `evalue` | `0.01` | próg e-value dla blastn |
| `qcovs` | `100` | minimalne pokrycie zapytania (%) |
| `blastSif` | `images/powb-blast.sif` | ścieżka do obrazu apptainera |

```bash
# pełny zestaw 100 genomów
nextflow run nextflow/main.nf --genomesDir genomes_all

# blastn z apptainera (pozostałe procesy dalej z conda)
nextflow run nextflow/main.nf -profile standard,apptainer
```

## Wyniki

| plik | Snakemake | Nextflow |
|---|---|---|
| ST każdego genomu | `results/snakemake/merge_mlst/merged_mlst.tsv` | `results/nextflow/merge_mlst/merged_mlst.tsv` |
| 1 sekwencja na ST | `results/snakemake/unique/unique_mlst.fna` | `results/nextflow/unique/unique_mlst.fna` |
| drzewo (Newick) | `results/snakemake/tree/tree.nwk` | `results/nextflow/tree/tree.nwk` |
| drzewo (obraz) | `results/snakemake/tree/tree.png` | `results/nextflow/tree/tree.png` |

Aby zacząć od czystego stanu, usuń `results/` (oraz `work/` i `.nextflow*`
po Nextflow). W Snakemake zmiana `genomesdir` nie usuwa plików pośrednich
poprzedniego zestawu, ale nie trafiają one do wyników końcowych, bo reguły
scalające biorą tylko pliki ze swojego `input`.

## Wyniki dla `genomes_all`

| ST | liczba genomów |
|---|---|
| 8 | 19 |
| 22 | 17 |
| 5 | 14 |
| 398 | 8 |
| 1, 59 | po 5 |
| 30, 239 | po 3 |
| 45 | 2 |
| −1 (brak przypisania) | 24 |

ST = −1 dostały:

- wszystkie 18 genomów innych gatunków gronkowców
  (*S. epidermidis*, *S. pseudintermedius* i inne), bo schemat MLST
  jest specyficzny dla gatunku;
- 6 genomów *S. aureus*: 2 mają tylko 6 z 7 loci, a 4 mają allel albo
  profil nieobecny w bazie.

Drzewo obejmuje 9 typów sekwencyjnych. Odległości są małe (≤ 0,005),
czego należy się spodziewać w obrębie jednego gatunku.
