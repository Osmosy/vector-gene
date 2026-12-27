# Источники и порядок поиска

Файл читает агент перед тем, как назвать факт, которого нет в файле результата. Адреса проверены 27.12.2026.
Новый источник сначала вписать сюда: `scripts/validate_docs.py` не пропустит сайт, который есть в навыках, а здесь нет.

## Порядок поиска

1. **Память модели — не источник.** Ответ другой модели, чужой чат и страница по личной ссылке тоже. Каждый
   факт искать заново, даже если он кажется известным.
2. **Сначала самое новое.** Перед разбором запустить `fetch_refs.py --check`. Для рекомендаций и баз найти
   последнюю версию, а не первую страницу поиска. В запрос добавлять текущий год.
3. **Официальный сайт важнее копии.** Копию с GitHub или другого сайта брать, только если оригинал недоступен.
   Рядом написать, чья это копия и от какого числа, и пересчитать по оригиналу, когда он откроется.
4. **Возраст считать по дате выпуска внутри файла.** Файл, скачанный сегодня, может содержать выпуск
   многолетней давности.
5. **Один разбор — один выпуск.** Числа из разных выпусков ClinVar не ставить рядом. Вышел новый — пересчитать
   находки, покрытие и сверку вместе. Старое число оставлять только с пометкой «для сравнения».
6. **Рекомендации проверять на замену.** Статья CPIC в PMC остаётся прежней, а поправки выходят на сайте
   ClinPGx. Открыть страницу рекомендации и прочитать раздел об обновлениях.
7. **Исследование важнее пересказа.** Письмо в редакцию, новость, блог и пресс-релиз ведут к исследованию, но
   его не заменяют. Проверить пометки об отзыве и исправлении.
8. **Источники спорят — назвать оба,** с годами, и сказать, какой новее и крупнее.
9. **Не открылось — так и написать.** По памяти и по отрывку из поиска не достраивать.
10. **У каждого числа из базы — дата выпуска,** у статьи — год и ссылка.

В базы отправлять по одному варианту на запрос, без имени человека и без его файла.

## Справочники на диске

Их скачивает `skills/vector/local_screening/scripts/fetch_refs.py`. При каждом запуске он сверяет копию с сервером и
берёт новый выпуск, если тот вышел.

| Справочник | Что даёт | Где | Как часто меняется |
|---|---|---|---|
| ClinVar | клиническое значение вариантов | [ftp.ncbi.nlm.nih.gov](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/) | [по описанию ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/) архивный выпуск выходит в первый четверг месяца, сайт обновляется по понедельникам |
| GenCC | тип наследования по генам | [thegencc.org](https://thegencc.org/) | сервер не сообщает; копия обновляется раз в 7 дней |
| PharmCAT | аллели и фенотипы лекарственных генов | [github.com/PharmGKB/PharmCAT](https://github.com/PharmGKB/PharmCAT) | закреплён v3.5.1, на 27.12.2026 последний; о новом `--check` предупредит |
| Каталог GWAS | маркеры частых болезней и признаков | [ftp.ebi.ac.uk](https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/), [сайт](https://www.ebi.ac.uk/gwas/) | дата выпуска указана на главной странице |
| PGS Catalog | полигенные оценки | [pgscatalog.org](https://www.pgscatalog.org/), файлы на [ftp.ebi.ac.uk](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/) | у каждой оценки свой номер, смотреть, нет ли новее |
| gnomAD, локальные частоты | частоты вариантов | [storage.googleapis.com](https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz) | не обновляется, это **версия 2**; находки проверять в живой базе |
| Ensembl | перевод координат GRCh37 → GRCh38 | [ftp.ensembl.org](https://ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/) | не меняется |
| 1000 Genomes, Beagle | панель и программа импутации | [ftp.1000genomes.ebi.ac.uk](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/), [faculty.washington.edu](https://faculty.washington.edu/browning/beagle/), [карты](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/) | проверять версию перед запуском |
| AlphaGenome, публичный архив | баллы AVI для SNV | [deepmind.google.com](https://deepmind.google.com/science/alphagenome/downloads), эталон — [api.genome.ucsc.edu](https://api.genome.ucsc.edu/) | по выпускам модели |

## Базы для одного варианта

| База | Для чего | Навык |
|---|---|---|
| [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) | перепроверка находки: выпуск на диске мог устареть | `clinvar_database` |
| [gnomAD](https://gnomad.broadinstitute.org/) | частота. Запрашивать `gnomad_r4`. Последний найденный выпуск — v4.1.2 от 28.09.2026, частоты в нём прежние; следить за [новостями](https://gnomad.broadinstitute.org/news/) | `gnomad_database` |
| [dbSNP](https://www.ncbi.nlm.nih.gov/snp/) | rsID, аллели, координаты | `dbsnp_database` |

Остальные базы коллекции и их условия — в [SKILL_LICENSES](upstream/science-skills-SKILL_LICENSES.md).

## Рекомендации, болезни, статьи

| Источник | Для чего | Как искать |
|---|---|---|
| [ClinPGx](https://www.clinpgx.org/) | рекомендации CPIC и DPWG, их поправки | [список CPIC](https://www.clinpgx.org/cpic/guidelines), [DPWG](https://www.clinpgx.org/page/dpwg). Страницы работают только с JavaScript: без него открывать в браузере или искать по названию рекомендации |
| [GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1116/) | болезнь, наследование, обследование; смотреть дату последней правки главы | поиск по гену |
| [MedlinePlus Genetics](https://medlineplus.gov/genetics/) | то же простыми словами, для `REPORT.md` | поиск по гену |
| [PubMed](https://pubmed.ncbi.nlm.nih.gov/) | поиск статей, пометки об отзыве | `pubmed_database` |
| [PubMed Central](https://pmc.ncbi.nlm.nih.gov/) | полный текст статей | через [Europe PMC](https://europepmc.org/): `literature_search_europepmc` |
| Сайты журналов по [DOI](https://doi.org/) | исправления и статьи не из PMC | `literature_search_openalex`, затем страница журнала |

## Статьи, на которые опираются правила

Год показывает, насколько вывод старый. Перед ссылкой проверить, не вышло ли что-то новее.

| Тема | Источник |
|---|---|
| Чипы часто ошибаются на редких вариантах | [BMJ 2021;372:n214](https://www.bmj.com/content/372/bmj.n214) |
| Список генов ACMG SF v3.3 | [PMID 40568962](https://pubmed.ncbi.nlm.nih.gov/40568962/), 2025 |
| Клопидогрел и CYP2C19 | [CPIC, 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9287492) |
| Статины и SLCO1B1, ABCG2, CYP2C9 | [CPIC, 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9035072) |
| Антидепрессанты | [CPIC, 2023](https://pubmed.ncbi.nlm.nih.gov/37032427/) |
| Пэгинтерферон и IFNL3 | [CPIC, 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC3904555) |
| Аспирин и G6PD | [ClinPGx](https://www.clinpgx.org/guidelineAnnotation/PA166279561) |
| Анемия от рибавирина и ITPA | [Gastroenterology, 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC3086671) |
| Церивастатин и рабдомиолиз | [Pharmacogenet Genomics, 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3076530) |
| Тикагрелор и SLCO1B1 | [Eur Heart J, 2015](https://doi.org/10.1093/eurheartj/ehv116) |
| Агонисты GLP-1: снижение веса и тошнота | [Nature, 2026](https://www.nature.com/articles/s41586-026-10330-z) |
| Кофеин и ADORA2A | [2010, привычка к кофеину](https://pmc.ncbi.nlm.nih.gov/articles/PMC3055635), [2010, опыт с плацебо](https://www.nature.com/articles/npp201071) |
| Витамин B12 и FUT2 | [Nature Genetics, 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2673801) |
| Витамин E | [Hum Mol Genet, 2011](https://pubmed.ncbi.nlm.nih.gov/21729881/) |
| Гены и спорт: тесты не рекомендованы | [согласованный вывод, 2015](https://pubmed.ncbi.nlm.nih.gov/26582191/) |
| Предсказание учёбы и поведения | [eLife 49962](https://elifesciences.org/articles/49962) |

Статьи, подобранные под находки конкретного человека, сюда не вносить: такой список выдаёт его генотип. Их место —
в отчёте внутри `data/patient/`.

## Вторичные источники

Помогают найти или перепроверить, но одни вывод не подтверждают.

| Источник | Для чего | Осторожно |
|---|---|---|
| [SNPedia](https://www.snpedia.com/) | сверить аллели и цепь маркера | правят добровольцы; описания часто старые |
| [GeneBe](https://genebe.net/) | сверить координаты и запись варианта | автоматическая классификация — не заключение |
| [vedasripada1/locus](https://github.com/vedasripada1/locus) | копии ClinVar и каталога GWAS, когда официальные сайты закрыты | чужой проект; в его копии ClinVar только записи с rsID; дату выпуска смотреть внутри файла |

## Не данные

[Google Fonts](https://fonts.google.com/) — шрифты для презентаций. Открытая презентация обращается к серверу Google;
если это лишнее, оставить системные шрифты.
