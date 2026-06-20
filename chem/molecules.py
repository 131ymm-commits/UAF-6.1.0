"""
Реальные π-сопряжённые молекулы для UAF v6.0 (домен: химия / КМ).
SMILES — каноническая запись эмпирически установленной связности этих
хорошо охарактеризованных соединений. Молекулярный граф (Hückel-граф)
извлекается как подграф sp2-углеродов π-системы.

Мост к КМ (теория Хюккеля, точно):
    энергии π-МО:  ε_k = α + β·λ_k   (β<0)
    => λmax матрицы смежности = энергия НИЖНЕЙ (самой связывающей) π-МО в |β|.
"""

# ── Полициклические ароматические углеводороды (ПАУ), реальные ───────────────
PAH = {
    "benzene":        ("c1ccccc1",                       6,  "арен"),
    "naphthalene":    ("c1ccc2ccccc2c1",                10,  "линейн.2"),
    "anthracene":     ("c1ccc2cc3ccccc3cc2c1",          14,  "линейн.3 (ацен)"),
    "phenanthrene":   ("c1ccc2ccc3ccccc3c2c1",          14,  "ангуляр.3"),
    "tetracene":      ("c1ccc2cc3cc4ccccc4cc3cc2c1",    18,  "линейн.4 (ацен)"),
    "chrysene":       ("c1ccc2ccc3c(c2c1)ccc1ccccc13",  18,  "ангуляр.4"),
    "triphenylene":   ("c1ccc2c(c1)c1ccccc1c1ccccc21",  18,  "ангуляр.симм"),
    "pyrene":         ("c1cc2ccc3cccc4ccc(c1)c2c34",    16,  "перикондес."),
    "perylene":       ("c1ccc2cccc3c2c1c1cccc2cccc3c12",20,  "перикондес."),
    "coronene":       ("c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", 24, "симм.диск"),
    "azulene":        ("C1=CC2=CC=CC=CC2=C1",            10,  "НЕальтернант 5-7"),
}

# ── Линейные полиены CnHn+2 (графы-пути Pn): λmax=2cos(π/(N+1)) ──────────────
POLYENE = {
    "ethylene":      ("C=C",            2),
    "butadiene":     ("C=CC=C",         4),
    "hexatriene":    ("C=CC=CC=C",      6),
    "octatetraene":  ("C=CC=CC=CC=C",   8),
    "decapentaene":  ("C=CC=CC=CC=CC=C",10),
}

# ── Аннулены CnHn (графы-циклы Cn): λmax=2 ВСЕГДА; тест (4n+2)-правила ───────
#   аромат. при n=4m+2 (6,10,14,18), антиаромат. при n=4m (4,8,12,16)
ANNULENE = {
    "[4]annulene":  ("C1=CC=C1",                 4,  "антиаром"),
    "[6]benzene":   ("C1=CC=CC=C1",              6,  "аромат"),
    "[8]annulene":  ("C1=CC=CC=CC=C1",           8,  "антиаром"),
    "[10]annulene": ("C1=CC=CC=CC=CC=C1",       10,  "аромат"),
    "[12]annulene": ("C1=CC=CC=CC=CC=CC=C1",    12,  "антиаром"),
    "[14]annulene": ("C1=CC=CC=CC=CC=CC=CC=C1", 14,  "аромат"),
    "[16]annulene": ("C1=CC=CC=CC=CC=CC=CC=CC=C1",16, "антиаром"),
    "[18]annulene": ("C1=CC=CC=CC=CC=CC=CC=CC=CC=C1",18,"аромат"),
}

# ── Ацены (линейные полиацены) — тренд λmax vs ВЗМО-НСМО ─────────────────────
ACENE = {
    "benzene_1":   ("c1ccccc1",                              6),
    "naphtha_2":   ("c1ccc2ccccc2c1",                       10),
    "anthra_3":    ("c1ccc2cc3ccccc3cc2c1",                 14),
    "tetra_4":     ("c1ccc2cc3cc4ccccc4cc3cc2c1",           18),
    "penta_5":     ("c1ccc2cc3cc4cc5ccccc5cc4cc3cc2c1",     22),
    "hexa_6":      ("c1ccc2cc3cc4cc5cc6ccccc6cc5cc4cc3cc2c1",26),
}
