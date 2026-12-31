# TAL R02a, DE7: Perturbált Israel- és Einstein–éter-illesztési könyvelés (v1.1, 2026-12-31)

- **Egyedüli szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Dokumentumtípus:** Jelentés / Technikai jegyzet (nem lektorált)
- **Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- **MI-közreműködési nyilatkozat:** Mesterséges intelligencia (Grok Bot) közreműködésével készült. Az MI nem szerző és nem lektor. Állapot: a szerző auditjára vár.

## Hatókör és explicit feltevések
- Perturbált Israel-illesztési mennyiségeket ([gamma_ab], [K_ab], [K], feltételes 8*pi*S_ab = -([K_ab] - bar_gamma_ab*[K]) folytonos indukált metrika esetén, GHY ugrássűrűség) és kanonikus Einstein–éter normálfluxus-ugrásokat ([u^mu], [J^{(1..4)}_{n,mu}], szimbolikus c1..c4) számít az előírt r_Sigma(theta) = R_ref + eps2*xi2*P2(cos(theta)) felületen (előírt, nem levezetett), párhuzamosan a KA-2 1. szinten (O(v^6, eps2^2)) és a kombinált KA-2 2. szint × eps2 útvonalon (O(v^6, s^2, eps2^1)).
- Az előírt off-shell tesztprofilokon számított geometriai ugrások szigorúan elválnak a megoldott csillagillesztéstől (csillag BVP itt nincs megoldva). A GR héjmentes Israel-feltételek nem lépnek automatikusan az Einstein–éter-illesztési feltételek helyébe, amelyek a rögzített akciótól és a felületi feszültség / felületi éterforrás feltevéseitől függenek.
- A Gauss-kompatibilitás és az örökölt G03 matematikai/numerikus kérdések, nem szabad konvencióválasztások. Nincs ágválasztás, rangsorolás vagy új D-szám; a DE6/DE7 részben elvégzett, nem lezárt; sigma_A^(3) nyitott; az örökölt G03 változatlanul FAIL.

## Ellenőrizhető előre rögzítés és futtatás tiszta kibontásból
- Elfogadási küszöbök: inputs/acceptance_criteria_v1_0.json (a v1.0-hoz képest változatlan); SHA-256 kivonata az inputs/acceptance_criteria_prefix_log.txt fájlban szerepel, és minden futáskor ellenőrzött. A napló azon állítása, hogy ez bármely kiértékelő kód megírása előtt történt, szerzői nyilatkozat; lásd az alábbi időbélyeg-megjegyzést.
- Futtatás tiszta kibontásból:
    sha256sum -c SHA256SUMS_DE7_israel_v1_1
    python3 scripts/run_all.py
- Várt kilépési kód: 2 (700/700 részfeladat-ellenőrzés sikeres, 20/20 negatív kontroll kimutatva, örökölt G03: FAIL).

## A v1.1 javításai (a szerző v1.0-ról szóló célzott auditja, IJ-01–IJ-03)
- A v1.1 a v1.0 (ZIP SHA-256 4179fc5e...) új, külön javított példánya; a v1.0 változatlan. Audit: jelentés TAL_R02a_DE7_Israel_v1_0_celzott_audit_HU.md (SHA-256 31fb3464...), audit JSON e9d2722b297909b7cbfeea1029acb53c66c4a149fc9577cbfbb2f7a6f7d8af77.json (SHA-256 006c71b1...). Megfeleltetés: CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md.
- IJ-01: a general_jump esetben az indukált metrika megszakad ([gamma_tth] v1_e0 = 1/25). S-jelölésű mennyiségei Q-típusú formális diagnosztikaként tároltak (Q_ab_pb_formal_diagnostic, Q_trace_formal_diagnostic, Q_sq_formal_diagnostic), Q_ab = -([K_ab] - ((gamma+ + gamma-)/2)[K]); nem Israel-féle felületi feszültség. A nyomképzés a bar_gi3 mennyiséget használja, amely a két inverz indukált metrika átlaga, nem az átlagolt metrika inverze. A 8*pi*S_ab név csak a folytonos indukált metrikájú konfigurációkra marad meg (flat_limit, schwarzschild_limit, spherical_shell_exact, matched_metric), a csupasz EH+GHY hatókörben. A számértékek változatlanok.
- IJ-02: a D30/E40/F60 precízióközi összevetés megőrzi a nagy pontosságú mpmath együtthatókat, és a különbséget mpmath-ban képzi; csak az összegzés alakul binary64 alakra. A negatív kontrollok helyreállítás utáni őrfeltétele a végességet és mind az abszolút, mind a skálázott hibát ellenőrzi az előre rögzített tűrésekhez képest. Az „aliasing-padló elérve” megfogalmazás értelmezés, nem külön kimutatott aliasing-azonosítás.
- IJ-03: a racionális többváltozós adatok a rögzített cos(theta0)=3/5, sin(theta0)=4/5 szög körüli lokális jetek; a numerikus útvonal ugyanezt a szöget használja. 1. szint: öt konfiguráció. 2. szint: két konfiguráció x öt variáció. A 2. szint bekötött orig-tilde kovariancia-kapui: jump_gamma_pb, jump_K_ab_pb, jump_K_trace, S_ab_pb (Q_ab), S_trace (Q_trace), GHY_jump_density, J1..J4 tan_pb, J1..J4 norm. Nem külön 2. szintű kapu: az S_sq (Q_sq), jump_n_dot_u, jump_Jn_u orig-tilde egyenlősége és a 2. szintű normál-tangens ortogonalitás.
- Előrögzítés: az inputs/acceptance_criteria_v1_0.json kritériumfájl változatlan (SHA-256 15283194...). Az előrögzítési napló időbélyege 2026-12-31T19:23:19+01:00, 101 másodperccel korábbi, mint a kritériumfájl fixed_at mezője, 2026-12-31T19:25:00+01:00; ez a metaadat-eltérés magyarázat nélküli. Az időbeli előrögzítés szerzői nyilatkozat. Visszamenőleges napló nem készült.

## Fájllista
- README_EN.md, README_HU.md: ez a leírás angolul és magyarul
- CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md: a v1.0 → v1.1 változások megfeleltetése az IJ-01, IJ-02, IJ-03 pontokkal
- SHA256SUMS_DE7_israel_v1_1: a csomag minden más fájljának SHA-256 kivonata
- TAL_R02a_DE7_Israel_Illesztes_v1_1_EN.pdf, TAL_R02a_DE7_Israel_Illesztes_v1_1_HU.pdf: technikai jegyzet
- inputs/acceptance_criteria_v1_0.json: elfogadási kritériumok (a v1.0-hoz képest változatlan)
- inputs/acceptance_criteria_prefix_log.txt: a kritériumfájl SHA-256 naplója (a v1.0-hoz képest változatlan)
- inputs/m5d_reference_star_v1_1.json: referenciacsillag-bemenet (örökölt G03)
- results/de7_israel_illesztes.json: számított eredmények
- scripts/compute.py, scripts/verify_results.py, scripts/run_all.py: számítás, ellenőrző, végponttól végpontig futtató
- scripts/israel_level1.py, scripts/israel_level2.py, scripts/surface_fields.py, scripts/jets5.py, scripts/symbolic_israel.py: pontos racionális és szimbolikus számítás
- scripts/numeric_crosscheck.py, scripts/numeric_negative.py: külön numerikus útvonal és futó numerikus negatív kontrollok
