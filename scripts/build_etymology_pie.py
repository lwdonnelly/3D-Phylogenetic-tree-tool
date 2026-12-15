#!/usr/bin/env python3
"""
Builds a rich Proto-Indo-European (PIE) Root-to-Cognate English Etymology Tree
(`web/public/data/etymology-pie.fractal.json`).

Structure:
  Proto-Indo-European (~4000 BCE)
    -> Semantic Domain (Body & Life, Kinship & Society, Nature & Cosmos, Motion & Craft, Mind & Speech)
      -> Reconstructed PIE Root (e.g. `*bʰer-` "to carry", `*wódr̥` "water", `*weyd-` "to see/know")
        -> Historical Branch (Germanic / Old English / Old Norse, Italic / Latin / Old French,
                              Hellenic / Ancient Greek, Celtic, Indo-Iranian / Sanskrit, Balto-Slavic)
          -> Modern English Cognates (with exact derivation chain in `glosses`)

Every cognate pair shares its real historical PIE root as its MRCA (e.g.,
`heart` × `courage` -> `*ḱḗr`, `water` × `whiskey` × `vodka` × `otter` -> `*wódr̥`,
`wheel` × `cycle` × `chakra` -> `*kʷel-`, `shirt` × `skirt` -> `*sker-`).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_FILE = ROOT / "web" / "public" / "data" / "etymology-pie.fractal.json"

# Color-coded by historical transmission branch into English
PALETTE = [
    "#38bdf8",  # 0 Germanic (Old English, Old Norse, Dutch, German) — sky
    "#f472b6",  # 1 Italic / Romance (Latin, Old French, Italian, Spanish) — pink
    "#a78bfa",  # 2 Hellenic (Ancient Greek) — violet
    "#2dd4bf",  # 3 Celtic (Irish, Scottish Gaelic, Welsh, Gaulish) — teal
    "#fb923c",  # 4 Indo-Iranian (Sanskrit, Persian, Hindi) — orange
    "#4ade80",  # 5 Balto-Slavic (Russian, Polish, Czech) — emerald
    "#facc15",  # 6 PIE Root / Domain — amber
    "#cbd5e1",  # 7 Proto-Indo-European Root — silver
]

BRANCH_COLOR = {
    "Germanic": 0,
    "Old English": 0,
    "Old Norse": 0,
    "Dutch / German": 0,
    "Italic / Latin": 1,
    "Old French / Norman": 1,
    "Italian / Spanish": 1,
    "Hellenic / Greek": 2,
    "Celtic": 3,
    "Indo-Iranian": 4,
    "Balto-Slavic": 5,
}

# Dataset: Domain -> list of (pie_root, meaning, { branch: [(word, derivation_gloss), ...] })
ETYMOLOGY_DATA: dict[str, list[tuple[str, str, dict[str, list[tuple[str, str]]]]]] = {
    "Body & Life": [
        ("*ḱḗr", "heart", {
            "Old English": [
                ("heart", "OE heorte ← PGmc *hertô ← PIE *ḱḗr"),
                ("hearten", "OE heorte + -en ← PIE *ḱḗr"),
            ],
            "Italic / Latin": [
                ("cordial", "Medieval Latin cordiālis ← Latin cor, cordis ('heart')"),
                ("accord", "Old French acorder ← Latin ad- + cor ('heart to heart')"),
                ("concord", "Latin concordia ('of one heart')"),
                ("discord", "Latin discordia ('hearts apart')"),
                ("record", "Old French recorder ← Latin re- + cor ('call back to heart')"),
                ("core", "prob. Old French coer ← Latin cor ('heart/center')"),
            ],
            "Old French / Norman": [
                ("courage", "Old French corage ← Vulgar Latin *corāticum ← cor ('heart')"),
                ("encourage", "Old French encoragier ← cor ('heart')"),
            ],
            "Hellenic / Greek": [
                ("cardiac", "Greek kardiakós ← kardía ('heart')"),
                ("cardiology", "Greek kardía ('heart') + -logía"),
                ("pericardium", "Greek perí ('around') + kardía ('heart')"),
            ],
            "Celtic": [
                ("creed (cf. *ḱred-dʰeh₁-)", "Latin crēdere ← PIE *ḱred- ('heart') + *dʰeh₁- ('place')"),
                ("credit", "Latin crēditum ('entrusted') ← PIE *ḱred-dʰeh₁- ('place one's heart')"),
                ("credible", "Latin crēdibilis ← PIE *ḱred-dʰeh₁-"),
            ],
        }),
        ("*h₃dónts", "tooth", {
            "Old English": [
                ("tooth", "OE tōþ ← PGmc *tanþs ← PIE *h₃dónts"),
                ("tusk", "OE tusc ← PGmc *tunþskaz ('having teeth')"),
            ],
            "Italic / Latin": [
                ("dentist", "French dentiste ← Latin dēns, dentis ('tooth')"),
                ("dental", "Latin dēns, dentis ('tooth')"),
                ("indent", "Old French endenter ← Latin in- + dēns ('notch like teeth')"),
                ("trident", "Latin tridēns ('three-toothed')"),
                ("al dente", "Italian ('to the tooth') ← Latin dēns"),
            ],
            "Old French / Norman": [
                ("dandelion", "Old French dent de lion ('lion's tooth') ← Latin dēns"),
            ],
            "Hellenic / Greek": [
                ("orthodontist", "Greek orthós ('straight') + odoús, odóntos ('tooth')"),
                ("mastodon", "Greek mastós ('breast') + odoús ('tooth')"),
                ("periodontal", "Greek perí + odoús ('around the tooth')"),
            ],
        }),
        ("*pṓds", "foot", {
            "Old English": [
                ("foot", "OE fōt ← PGmc *fōts ← PIE *pṓds"),
                ("fetter", "OE feter ← PGmc *feterō ('foot-shackle')"),
                ("fetch", "OE feċċan (related to *fōt / stepping to get)"),
            ],
            "Italic / Latin": [
                ("pedal", "Latin pedālis ← pēs, pedis ('foot')"),
                ("pedestrian", "Latin pedester ('on foot')"),
                ("expedition", "Latin expedīre ('free the feet from shackles')"),
                ("impede", "Latin impedīre ('shackle the feet')"),
                ("biped", "Latin bipēs ('two-footed')"),
                ("centipede", "Latin centipeda ('hundred-footed')"),
                ("pioneer", "Old French peonier ('foot soldier') ← Latin pedō"),
                ("pawn", "Old French peon ('foot soldier') ← Latin pedō"),
                ("peon", "Spanish peón ('foot soldier / laborer') ← Latin pedō"),
            ],
            "Hellenic / Greek": [
                ("podiatrist", "Greek poús, podós ('foot') + iatrós ('healer')"),
                ("octopus", "Greek oktṓ ('eight') + poús ('foot')"),
                ("tripod", "Greek trípous ('three-footed')"),
                ("platypus", "Greek platýpous ('flat-footed')"),
                ("antipodes", "Greek antípodes ('feet opposite')"),
                ("pew", "Old French puie ← Latin podium ← Greek pódion ('little foot')"),
                ("podium", "Latin podium ← Greek pódion ('base/foot')"),
                ("pilot", "Italian pilota ← Greek pēdón ('steering oar/blade')"),
            ],
            "Indo-Iranian": [
                ("pajamas", "Hindi/Urdu pāyjāma ← Persian pāy ('foot/leg') + jāma ('garment')"),
            ],
        }),
        ("*gʷíh₃weti", "to live", {
            "Old English": [
                ("quick", "OE cwic ('alive, living') ← PGmc *kwikwaz ← PIE *gʷih₃wós"),
                ("quicksilver", "OE cwicseolfor ('living silver')"),
            ],
            "Italic / Latin": [
                ("vivid", "Latin vīvidus ← vīvere ('to live')"),
                ("vital", "Latin vītālis ← vīta ('life')"),
                ("vitamin", "Latin vīta ('life') + amine"),
                ("survive", "Old French survivre ← Latin super- + vīvere ('live beyond')"),
                ("revive", "Latin revīvere ('live again')"),
                ("convivial", "Latin convīvium ('living/feasting together')"),
                ("viper", "Latin vīpera ← *vīvīpara ('bearing live young')"),
                ("aquavit", "Latin aqua vītae ('water of life')"),
            ],
            "Hellenic / Greek": [
                ("biology", "Greek bíos ('life') + -logía"),
                ("biography", "Greek bíos ('life') + -graphía"),
                ("antibiotic", "Greek antí + biotikós ('against life')"),
                ("symbiosis", "Greek sýn ('together') + bíōsis ('living')"),
                ("microbe", "Greek mikrós + bíos ('tiny life')"),
                ("zoo", "Greek zōîon ('living animal') ← PIE *gʷih₃yóm"),
                ("zodiac", "Greek zōidiakós ('circle of little animals')"),
                ("hygiene", "Greek hygieinós ← *h₁su-gʷih₃- ('well-living')"),
            ],
            "Indo-Iranian": [
                ("jiva", "Sanskrit jīva ('living being / soul') ← PIE *gʷih₃wós"),
            ],
        }),
        ("*ǵénh₁tis", "to give birth, beget, kin", {
            "Old English": [
                ("kin", "OE cynn ('family, kind') ← PGmc *kunją ← PIE *ǵénh₁tis"),
                ("kind", "OE ġecynd ('nature, birth-group')"),
                ("king", "OE cyning ('leader of the kin') ← PGmc *kuningaz"),
            ],
            "Italic / Latin": [
                ("genus", "Latin genus ('race, birth, kind')"),
                ("general", "Latin generālis ← genus"),
                ("generate", "Latin generāre ('to beget')"),
                ("genius", "Latin genius ('inborn spirit')"),
                ("gentle", "Old French gentil ← Latin gentīlis ('of noble clan')"),
                ("engine", "Old French engin ← Latin ingenium ('inborn talent')"),
                ("pregnant", "Latin praegnāns ← prae- + gnāscī ('before birth')"),
                ("nation", "Latin nātiō ('birth, tribe') ← gnāscī"),
                ("nature", "Latin nātūra ('birth, character')"),
                ("native", "Latin nātīvus ('inborn')"),
                ("naive", "French naïf ← Latin nātīvus ('natural/artless')"),
                ("germ", "Latin germen ('sprout, seed')"),
                ("benign", "Latin benignus ('well-born, kind')"),
                ("malignant", "Latin malignus ('ill-born')"),
            ],
            "Hellenic / Greek": [
                ("gene", "Greek génos ('race, birth, offspring')"),
                ("genesis", "Greek génesis ('origin, creation')"),
                ("hydrogen", "Greek hýdōr + -genḗs ('water-begetter')"),
                ("oxygen", "Greek oxýs + -genḗs ('acid-begetter')"),
                ("gonad", "Greek gonḗ ('seed, generation')"),
            ],
        }),
        ("*mer-", "to die, rub away", {
            "Old English": [
                ("murder", "OE morþor ← PGmc *murþrą ← PIE *mŕ̥trom"),
            ],
            "Italic / Latin": [
                ("mortal", "Latin mortālis ← mors, mortis ('death')"),
                ("immortal", "Latin immortālis ('undying')"),
                ("morgue", "French morgue (assoc. with Latin mors)"),
                ("mortgage", "Old French mort gage ('dead pledge')"),
                ("morbid", "Latin morbidus ← morbus ('disease')"),
                ("mortify", "Latin mortificāre ('make dead')"),
            ],
            "Hellenic / Greek": [
                ("ambrosia", "Greek ambrósios ← *n̥-mrtós ('immortal food of the gods')"),
                ("amaranth", "Greek amárantos ('unfading')"),
            ],
            "Indo-Iranian": [
                ("amrita", "Sanskrit amṛta ('immortal nectar') ← PIE *n̥-mrtós"),
            ],
        }),
        ("*h₁ed-", "to eat", {
            "Old English": [
                ("eat", "OE etan ← PGmc *etaną ← PIE *h₁ed-"),
                ("fret", "OE fretan ('devour, eat away') ← *fra- + *etaną"),
            ],
            "Italic / Latin": [
                ("edible", "Late Latin edibilis ← Latin edere ('to eat')"),
                ("obese", "Latin obēsus ('having eaten itself fat') ← ob- + edere"),
                ("esculent", "Latin ēsculentus ('fit to eat')"),
                ("comestible", "French ← Latin com- + edere ('eat up')"),
                ("etch", "Dutch etsen ← German ätzen ('make eat / corrode')"),
            ],
            "Hellenic / Greek": [
                ("anodyne", "Greek an- + odýnē ('without gnawing pain') ← PIE *h₁ed-"),
            ],
        }),
        ("*h₂ókʷ-", "eye, to see", {
            "Old English": [
                ("eye", "OE ēaġe ← PGmc *augô ← PIE *h₃ekʷ-"),
                ("daisy", "OE dæġes ēaġe ('day's eye')"),
            ],
            "Old Norse": [
                ("window", "Old Norse vindauga ('wind-eye')"),
            ],
            "Italic / Latin": [
                ("ocular", "Latin oculāris ← oculus ('eye')"),
                ("binoculars", "Latin bīnī + oculus ('two eyes')"),
                ("monocle", "French ← Latin ūnus/Greek mónos + oculus"),
                ("inoculate", "Latin inoculāre ('graft a bud/eye into a plant')"),
                ("antler", "Old French antoillier ← Latin *ante-oculāris ('before the eyes')"),
                ("ogle", "Low German oegeln ← PGmc *augô ('eye')"),
            ],
            "Hellenic / Greek": [
                ("optic", "Greek optikós ← ópsis ('sight/eye')"),
                ("autopsy", "Greek autopsía ('seeing with one's own eyes')"),
                ("biopsy", "Greek bíos + ópsis ('view of living tissue')"),
                ("cyclops", "Greek kýklōps ('round-eyed')"),
                ("myopia", "Greek mýōps ('shut-eyed / nearsighted')"),
                ("synopsis", "Greek sýn + ópsis ('seeing together')"),
            ],
        }),
        ("*h₂enǵʰ-", "tight, painfully constricted, narrow", {
            "Old Norse": [
                ("anger", "Old Norse angr ('grief, affliction') ← PGmc *angaz ← PIE *h₂enǵʰ-"),
            ],
            "Dutch / German": [
                ("angst", "German Angst ('fear, tightness') ← PGmc *angustiz"),
            ],
            "Italic / Latin": [
                ("anxious", "Latin ānxius ← angere ('to choke, squeeze')"),
                ("anxiety", "Latin ānxietās ← angere"),
                ("anguish", "Old French anguisse ← Latin angustia ('narrowness, distress')"),
                ("angina", "Latin angina ('choking pain') ← Greek ankhónē"),
            ],
        }),
    ],
    "Kinship & Society": [
        ("*ph₂tḗr", "father", {
            "Old English": [
                ("father", "OE fæder ← PGmc *fadēr ← PIE *ph₂tḗr"),
            ],
            "Italic / Latin": [
                ("paternal", "Latin paternus ← pater ('father')"),
                ("patriot", "French patriote ← Greek patriṓtēs ← patḗr ('fatherland')"),
                ("patron", "Latin patrōnus ('protector, father-figure')"),
                ("pattern", "Old French patron ('model/patron') ← Latin pater"),
                ("patrician", "Latin patricius ('noble father')"),
                ("expatriate", "Latin ex- + patria ('out of fatherland')"),
                ("perpetrate", "Latin per- + patrāre ('bring to pass like a father')"),
                ("padre", "Spanish/Italian padre ← Latin pater"),
            ],
            "Hellenic / Greek": [
                ("patriarch", "Greek patriárkhēs ('father-ruler')"),
                ("patristic", "Greek patḗr ('church fathers')"),
            ],
        }),
        ("*méh₂tēr", "mother", {
            "Old English": [
                ("mother", "OE mōdor ← PGmc *mōdēr ← PIE *méh₂tēr"),
            ],
            "Italic / Latin": [
                ("maternal", "Latin māternus ← māter ('mother')"),
                ("matrix", "Latin mātrīx ('womb, breeding source') ← māter"),
                ("matter", "Old French matere ← Latin māteria ('timber / mother-substance')"),
                ("material", "Latin māteriālis ← māteria ('source-stuff')"),
                ("matrimony", "Latin mātrimōnium ('motherhood / marriage')"),
                ("matron", "Latin mātrōna ('married woman')"),
            ],
            "Hellenic / Greek": [
                ("metropolis", "Greek mētropolis ('mother-city') ← mḗtēr + pólis"),
                ("metro", "short for metropolitan ← Greek mḗtēr ('mother-city')"),
            ],
        }),
        ("*bʰréh₂tēr", "brother", {
            "Old English": [
                ("brother", "OE brōþor ← PGmc *brōþēr ← PIE *bʰréh₂tēr"),
                ("brethren", "Middle English plural of brother"),
            ],
            "Italic / Latin": [
                ("fraternal", "Latin frāternus ← frāter ('brother')"),
                ("fraternity", "Latin frāternitās ('brotherhood')"),
                ("fratricide", "Latin frāter + -cīda ('brother-killing')"),
            ],
            "Old French / Norman": [
                ("friar", "Old French frere ('brother') ← Latin frāter"),
            ],
            "Hellenic / Greek": [
                ("phratry", "Greek phrātría ('clan / brotherhood')"),
            ],
            "Indo-Iranian": [
                ("pal", "Romani phral ('brother') ← Sanskrit bhrātṛ ← PIE *bʰréh₂tēr"),
            ],
        }),
        ("*gʷḗn", "woman", {
            "Old English": [
                ("queen", "OE cwēn ('woman, wife, queen') ← PGmc *kwēniz ← PIE *gʷḗn"),
                ("quean", "OE cwene ('woman, hussy')"),
            ],
            "Hellenic / Greek": [
                ("gynecology", "Greek gynḗ ('woman') + -logía"),
                ("misogyny", "Greek mîsos ('hatred') + gynḗ ('woman')"),
                ("androgynous", "Greek anḗr ('man') + gynḗ ('woman')"),
            ],
            "Celtic": [
                ("banshee", "Irish bean sí ('woman of the fairy mound') ← Proto-Celtic *benā ← PIE *gʷḗn"),
            ],
            "Indo-Iranian": [
                ("zenana", "Persian zanāna ← zan ('woman') ← PIE *gʷḗn"),
            ],
        }),
        ("*wíh₁ros", "man, hero", {
            "Old English": [
                ("werewolf", "OE werwulf ('man-wolf') ← PGmc *weraz ← PIE *wíh₁ros"),
                ("world", "OE weorold ('age of man') ← *weraz ('man') + *aldiz ('age')"),
            ],
            "Italic / Latin": [
                ("virile", "Latin virīlis ← vir ('man')"),
                ("virtue", "Old French vertu ← Latin virtūs ('manliness, excellence')"),
                ("virtual", "Medieval Latin virtuālis ← virtūs"),
                ("triumvirate", "Latin triumvir ('board of three men')"),
            ],
            "Italian / Spanish": [
                ("virtuoso", "Italian virtuoso ← Latin virtūs"),
            ],
        }),
        ("*gʰóstis", "stranger, guest, host", {
            "Old Norse": [
                ("guest", "Old Norse gestr ← PGmc *gastiz ← PIE *gʰóstis"),
            ],
            "Italic / Latin": [
                ("host", "Old French hoste ← Latin hospes ('guest-master') ← *gʰósti-potis"),
                ("hostile", "Latin hostīlis ← hostis ('stranger, enemy')"),
                ("hospital", "Old French hospital ← Latin hospitālis ('guest-house')"),
                ("hotel", "French hôtel ← Old French hostel ← Latin hospitāle"),
                ("hostel", "Old French hostel ← Latin hospitāle"),
                ("hospitality", "Latin hospitālitās ('friendliness to strangers')"),
                ("hospice", "French hospice ← Latin hospitium"),
            ],
            "Hellenic / Greek": [
                ("xeno- / xenophobia", "Greek xénos ('stranger/guest') — parallel IE social concept"),
            ],
        }),
        ("*h₃rēǵ-", "to straighten, guide, rule, king", {
            "Old English": [
                ("right", "OE riht ('straight, just') ← PGmc *rehtaz ← PIE *h₃reǵtós"),
                ("rack", "Middle Dutch rec ('stretching frame')"),
                ("rich", "OE rīċe ('powerful, wealthy') ← Proto-Celtic *rīgs ← PIE *h₃rḗǵs"),
            ],
            "Dutch / German": [
                ("reich", "German Reich ('realm, empire') ← PGmc *rīkiją"),
            ],
            "Italic / Latin": [
                ("regal", "Latin rēgālis ← rēx, rēgis ('king')"),
                ("reign", "Old French reignier ← Latin rēgnāre ('to rule')"),
                ("realm", "Old French reialme ← Latin rēgālis"),
                ("royal", "Old French roial ← Latin rēgālis"),
                ("region", "Latin regiō ('direction, boundary, district')"),
                ("regular", "Latin rēgula ('straightedge, rule')"),
                ("rule", "Old French reule ← Latin rēgula ('straight stick')"),
                ("direct", "Latin dīrēctus ('made straight')"),
                ("correct", "Latin corrēctus ('straightened together')"),
                ("erect", "Latin ērēctus ('set straight up')"),
                ("rectangle", "Latin rēctus ('right/straight') + angulus"),
                ("escort", "French escorte ← Latin ex- + corrigere ('guide straight')"),
                ("dress", "Old French dresser ← Latin dīrēctus ('arrange straight')"),
                ("alert", "Italian all'erta ('on the watch-height') ← Latin ērēctus"),
                ("surge", "Latin surgere ← sub- + regere ('rise straight up')"),
                ("source", "Old French sourse ← Latin surgere ('spring up')"),
            ],
            "Indo-Iranian": [
                ("rajah", "Hindi/Sanskrit rājan ('king') ← PIE *h₃rḗǵs"),
                ("maharaja", "Sanskrit mahā-rājan ('great king')"),
            ],
        }),
        ("*nómn̥", "name", {
            "Old English": [
                ("name", "OE nama ← PGmc *namô ← PIE *h₁nómn̥"),
            ],
            "Italic / Latin": [
                ("nominal", "Latin nōminālis ← nōmen ('name')"),
                ("nominate", "Latin nōmināre ('to name')"),
                ("noun", "Anglo-Norman noun ← Latin nōmen"),
                ("pronoun", "Latin prōnōmen ('in place of a name')"),
                ("renown", "Old French renomer ('make famous by name')"),
                ("ignominy", "Latin ignōminia ('loss of good name')"),
                ("nomenclature", "Latin nōmen + calāre ('name-calling')"),
            ],
            "Hellenic / Greek": [
                ("anonymous", "Greek an- + ónoma ('without a name')"),
                ("synonym", "Greek sýn + ónoma ('same name')"),
                ("pseudonym", "Greek pseûdos + ónoma ('false name')"),
                ("onomatopoeia", "Greek ónoma + poieîn ('name-making')"),
            ],
        }),
        ("*dóm-", "house, household", {
            "Old English": [
                ("timber", "OE timber ('building wood') ← PGmc *timrą ← PIE *dém- ('build')"),
            ],
            "Italic / Latin": [
                ("domestic", "Latin domesticus ← domus ('house')"),
                ("dome", "French dôme ← Latin domus ('house of God / cupola')"),
                ("domain", "Old French demeine ← Latin dominium ('lord's house/land')"),
                ("dominate", "Latin dominārī ← dominus ('master of the house')"),
                ("danger", "Old French dangier ← Latin *dominiārium ('power of a lord')"),
                ("dungeon", "Old French donjon ← Latin *dominiō ('lord's tower')"),
                ("dame", "Old French dame ← Latin domina ('mistress of the house')"),
                ("madam", "Old French ma dame ('my lady') ← Latin domina"),
                ("domino", "French/Italian ← Latin dominus"),
            ],
            "Hellenic / Greek": [
                ("despot", "Greek despótēs ← *dems-potis ('house-master')"),
            ],
        }),
    ],
    "Nature & Cosmos": [
        ("*dyḗws", "sky, shine, day, sky-god", {
            "Old English": [
                ("Tuesday", "OE Tīwesdæġ ('day of Tiw, Germanic sky/war god') ← PIE *deywós"),
            ],
            "Italic / Latin": [
                ("deity", "Latin deitās ← deus ('god, shining one')"),
                ("divine", "Latin dīvīnus ← dīvus ('godlike')"),
                ("Jupiter", "Latin Iūpiter ← *Dyēus-patēr ('Sky-Father')"),
                ("jovial", "Latin Ioviālis ('of Jupiter, cheerful')"),
                ("dial", "Medieval Latin diālis ← diēs ('day / sundial')"),
                ("diary", "Latin diārium ('daily record') ← diēs"),
                ("meridian", "Latin merīdiānus ('mid-day')"),
                ("dismal", "Old French dis mal ← Latin diēs malī ('unlucky days')"),
                ("adieu", "French à Dieu ('to God') ← Latin deus"),
            ],
            "Old French / Norman": [
                ("journal", "Old French journal ← Latin diurnālis ('daily')"),
                ("journey", "Old French jornee ('a day's travel') ← Latin diurnum"),
                ("sojourn", "Old French sojorner ('stay for a day')"),
            ],
            "Hellenic / Greek": [
                ("Zeus", "Greek Zeús ← PIE *Dyḗws ('Sky-Father')"),
                ("psychedelic", "Greek psykhḗ + dēloûn ('mind-manifesting/shining') ← *deyw-"),
            ],
            "Indo-Iranian": [
                ("deva", "Sanskrit devá ('shining one, deity') ← PIE *deywós"),
                ("diva", "Italian diva ('goddess') ← Latin dīva"),
            ],
        }),
        ("*h₂stḗr", "star", {
            "Old English": [
                ("star", "OE steorra ← PGmc *sternô ← PIE *h₂stḗr"),
            ],
            "Italic / Latin": [
                ("stellar", "Latin stellāris ← stēlla ('star')"),
                ("constellation", "Latin cōnstēllātiō ('set with stars')"),
            ],
            "Italian / Spanish": [
                ("disaster", "Italian disastro ← dis- + astro ('ill-starred event')"),
            ],
            "Hellenic / Greek": [
                ("astronomy", "Greek ástron ('star') + nómos ('law')"),
                ("astronaut", "Greek ástron ('star') + naútēs ('sailor')"),
                ("asteroid", "Greek asteroeidḗs ('star-like')"),
                ("asterisk", "Greek asterískos ('little star')"),
                ("aster", "Greek astḗr ('star-shaped flower')"),
            ],
        }),
        ("*wódr̥", "water", {
            "Old English": [
                ("water", "OE wæter ← PGmc *watōr ← PIE *wódr̥"),
                ("wet", "OE wǣt ← PGmc *wētaz ← PIE *wēd-"),
                ("otter", "OE otor ← PGmc *utraz ('water-creature') ← PIE *udrós"),
                ("wash", "OE wæscan ← PGmc *waskaną"),
                ("winter", "OE winter ('wet season') ← PGmc *wintruz"),
            ],
            "Italic / Latin": [
                ("undulate", "Latin undulāre ← unda ('wave') ← PIE *ud-n-"),
                ("inundate", "Latin inundāre ('overflow with waves')"),
                ("abound", "Old French abonder ← Latin abundāre ('overflow like waves')"),
                ("redundant", "Latin redundāns ('surging back in waves')"),
                ("surround", "Old French suronder ← Latin super- + undāre ('overflow around')"),
            ],
            "Hellenic / Greek": [
                ("hydra", "Greek hýdra ('water serpent') ← PIE *udréh₂"),
                ("hydrate", "Greek hýdōr ('water')"),
                ("hydraulic", "Greek hýdōr + aulós ('water-pipe')"),
                ("hydroelectric", "Greek hýdōr ('water') + electric"),
                ("dropsy", "Old French idropisie ← Greek hýdrōps ('watery swelling')"),
            ],
            "Celtic": [
                ("whiskey", "Scottish/Irish uisce beatha ('water of life') ← Proto-Celtic *udenskyos ← PIE *wódr̥"),
            ],
            "Balto-Slavic": [
                ("vodka", "Russian vódka ('little water') ← vodá ← PIE *wódr̥"),
            ],
        }),
        ("*péh₂wr̥", "fire", {
            "Old English": [
                ("fire", "OE fȳr ← PGmc *fōr ← PIE *péh₂wr̥"),
            ],
            "Hellenic / Greek": [
                ("pyre", "Greek pyrā́ ← pŷr ('fire')"),
                ("pyromania", "Greek pŷr ('fire') + manía"),
                ("pyrotechnics", "Greek pŷr ('fire') + tékhnē ('craft')"),
                ("pyrite", "Greek pyrítēs ('fire-stone / fool's gold')"),
                ("empyrean", "Greek empýrios ('in the highest fiery heaven')"),
            ],
        }),
        ("*dʰéǵʰōm", "earth, ground", {
            "Old English": [
                ("bridegroom", "OE brȳdguma ('bride-man / earthling') ← PGmc *gumô ← PIE *dʰǵʰm̥mō"),
            ],
            "Italic / Latin": [
                ("human", "Latin hūmānus ← homō ('earthling, human') ← PIE *dʰǵʰm̥mō"),
                ("homicide", "Latin homicīda ('human-killer')"),
                ("homage", "Old French homage ← Latin homō ('man/vassal')"),
                ("humble", "Old French humble ← Latin humilis ('low, near the ground') ← humus"),
                ("humiliate", "Latin humiliāre ('bring to the ground')"),
                ("humus", "Latin humus ('earth, rich soil')"),
                ("exhume", "Latin ex- + humāre ('dig out of earth')"),
                ("posthumous", "Latin postumus (folk-etym. with humus 'after burial')"),
            ],
            "Hellenic / Greek": [
                ("chameleon", "Greek khamailéōn ('ground-lion') ← khamaí ('on the earth')"),
                ("chamomile", "Greek khamaímēlon ('earth-apple')"),
                ("chthonic", "Greek khthṓn ('earth, underworld')"),
                ("autochthonous", "Greek autókhthōn ('sprung from the earth itself')"),
            ],
        }),
        ("*dóru", "tree, oak, firm, true", {
            "Old English": [
                ("tree", "OE trēow ← PGmc *trewą ← PIE *dóru"),
                ("true", "OE trēowe ('steadfast as an oak') ← PGmc *triwwiz"),
                ("truth", "OE trēowþ ('faithfulness, steadfastness')"),
                ("trough", "OE trog ('hollowed wooden vessel')"),
                ("tar", "OE teoru ('tree-resin') ← PGmc *terwą"),
            ],
            "Old Norse": [
                ("trust", "Old Norse traust ('firmness, confidence') ← PGmc *traustą"),
            ],
            "Old French / Norman": [
                ("truce", "ME trewes ← OE trēowa ('pledges of faithfulness')"),
            ],
            "Hellenic / Greek": [
                ("dryad", "Greek dryás ('oak/tree nymph') ← drŷs ('oak')"),
                ("rhododendron", "Greek rhódon ('rose') + déndron ('tree')"),
                ("dendrite", "Greek dendrítēs ('tree-like')"),
            ],
            "Celtic": [
                ("druid", "Gaulish *druwids ('oak-knower') ← PIE *dóru ('oak') + *weyd- ('know')"),
            ],
            "Italic / Latin": [
                ("endure", "Old French endurer ← Latin dūrus ('hard as oak')"),
                ("durable", "Latin dūrābilis ← dūrus ('hard, lasting')"),
                ("during", "Latin dūrāre ('last, endure')"),
            ],
        }),
        ("*gʷṓws", "cow, ox, cattle", {
            "Old English": [
                ("cow", "OE cū ← PGmc *kūz ← PIE *gʷṓws"),
            ],
            "Old French / Norman": [
                ("beef", "Old French boef ← Latin bōs, bovis ('ox, cow')"),
            ],
            "Italic / Latin": [
                ("bovine", "Latin bovīnus ← bōs ('cow/ox')"),
                ("bugle", "Old French bugle ('wild ox horn') ← Latin būculus"),
            ],
            "Hellenic / Greek": [
                ("butter", "OE butere ← Latin būtȳrum ← Greek boútȳron ('cow-cheese')"),
                ("buffalo", "Italian bufalo ← Greek boúbalos ('wild ox')"),
                ("bucolic", "Greek boukolikós ('cowherd / pastoral')"),
                ("bulimia", "Greek boulimía ('ox-hunger')"),
            ],
            "Indo-Iranian": [
                ("gaur", "Hindi gaur ← Sanskrit gaura / go ('wild ox')"),
            ],
        }),
        ("*ḱwṓ", "dog", {
            "Old English": [
                ("hound", "OE hund ← PGmc *hundaz ← PIE *ḱwn̥tós"),
            ],
            "Italic / Latin": [
                ("canine", "Latin canīnus ← canis ('dog')"),
                ("canary", "Spanish Canarias ← Latin Insulae Canariae ('Islands of Dogs')"),
                ("kennel", "Anglo-Norman kenil ← Latin canīle ('dog-house')"),
                ("chenille", "French chenille ('caterpillar / little dog') ← Latin canicula"),
            ],
            "Hellenic / Greek": [
                ("cynic", "Greek kynikós ('dog-like' — nickname of Diogenes's school) ← kýōn"),
                ("cynosure", "Greek kynósoura ('dog's tail' — Ursa Minor / focal point)"),
            ],
        }),
        ("*wĺ̥kʷos", "wolf", {
            "Old English": [
                ("wolf", "OE wulf ← PGmc *wulfaz ← PIE *wĺ̥kʷos"),
            ],
            "Italic / Latin": [
                ("lupine", "Latin lupīnus ← lupus ('wolf')"),
                ("lupus", "Latin lupus ('wolf')"),
            ],
            "Hellenic / Greek": [
                ("lycanthrope", "Greek lýkos ('wolf') + ánthrōpos ('human')"),
                ("lyceum", "Greek Lýkeion ('temple of Apollo Lykeios, wolf-god')"),
            ],
        }),
        ("*h₂eḱ-", "sharp, pointed, stone", {
            "Old English": [
                ("edge", "OE eċġ ← PGmc *agjō ← PIE *h₂eḱ-"),
                ("hammer", "OE hamor ('stone tool') ← PGmc *hamaraz ← PIE *h₂éḱmō ('stone')"),
                ("heaven", "OE heofon (related to *h₂éḱmō 'stony vault of the sky')"),
                ("ear (of grain)", "OE ēar ('sharp husk') ← PGmc *ahaz"),
            ],
            "Old Norse": [
                ("egg (on)", "Old Norse eggja ('incite, sharpen')"),
            ],
            "Italic / Latin": [
                ("acid", "Latin acidus ('sharp, sour')"),
                ("acute", "Latin acūtus ('sharpened')"),
                ("acrid", "Latin ācer ('sharp, pungent')"),
                ("eager", "Old French aigre ('keen, sharp') ← Latin ācer"),
                ("vinegar", "Old French vin aigre ('sharp/sour wine')"),
                ("acumen", "Latin acūmen ('sharp point / insight')"),
                ("acupuncture", "Latin acus ('needle') + punctūra"),
                ("mediocre", "Latin mediocris ('halfway up a jagged peak')"),
            ],
            "Hellenic / Greek": [
                ("acme", "Greek akmḗ ('highest point, sharp edge')"),
                ("acne", "corruption of Greek akmḗ ('facial eruption/point')"),
                ("acrobat", "Greek ákros ('top/tip') + baínein ('walk')"),
                ("acropolis", "Greek ákros ('high') + pólis ('city')"),
                ("acronym", "Greek ákros ('tip/initial') + ónoma ('name')"),
                ("oxymoron", "Greek oxýs ('sharp') + mōrós ('dull')"),
            ],
        }),
    ],
    "Motion & Craft": [
        ("*bʰer-", "to carry, bear children", {
            "Old English": [
                ("bear (carry)", "OE beran ← PGmc *beraną ← PIE *bʰer-"),
                ("birth", "Old Norse byrðr ← PGmc *gaburþiz ('bearing')"),
                ("burden", "OE byrþen ('load carried')"),
                ("barrow", "OE bearwe ('carrying frame')"),
                ("bier", "OE bǣr ('frame for carrying a body')"),
                ("bring", "OE bringan ← PGmc *bringaną (blended with *bʰer-)"),
            ],
            "Italic / Latin": [
                ("fertile", "Latin fertilis ← ferre ('to bear/carry')"),
                ("transfer", "Latin trānsferre ('carry across')"),
                ("confer", "Latin cōnferre ('bring together')"),
                ("offer", "Latin offerre ('carry toward')"),
                ("refer", "Latin referre ('carry back')"),
                ("prefer", "Latin praeferre ('carry before')"),
                ("differ", "Latin differre ('carry apart')"),
                ("suffer", "Latin sufferre ('bear from underneath')"),
                ("circumference", "Latin circum- + ferre ('carry around')"),
                ("aquifer", "Latin aqua + ferre ('water-bearer')"),
                ("Lucifer", "Latin lūx + ferre ('light-bringer')"),
                ("fortune", "Latin fortūna ← fors ('what is brought by chance')"),
            ],
            "Hellenic / Greek": [
                ("metaphor", "Greek metaphorá ('carrying across') ← metá + phérein"),
                ("euphoria", "Greek euphoría ('bearing well')"),
                ("phosphorus", "Greek phōsphóros ('light-bringer')"),
                ("periphery", "Greek periphéreia ('carrying around')"),
                ("semaphore", "Greek sêma ('sign') + phorós ('bearer')"),
                ("paraphernalia", "Greek parápherna ('goods brought beyond dowry')"),
                ("Christopher", "Greek Khristóphoros ('Christ-bearer')"),
            ],
            "Indo-Iranian": [
                ("Bharat", "Sanskrit Bhārata ← PIE *bʰer- ('to bear/maintain')"),
            ],
        }),
        ("*kʷel-", "to turn, revolve, dwell", {
            "Old English": [
                ("wheel", "OE hwēol ← PGmc *hwewlą ← PIE *kʷékʷlos ('revolver')"),
            ],
            "Italic / Latin": [
                ("collar", "Latin collāre ← collum ('neck — what turns')"),
                ("colony", "Latin colōnia ← colere ('till, dwell, revolve around')"),
                ("culture", "Latin cultūra ← colere ('cultivate')"),
                ("cultivate", "Medieval Latin cultivāre ← colere"),
                ("cult", "Latin cultus ('care, worship')"),
                ("pulley", "Old French polie ← Greek pólos ('pivot/axis')"),
            ],
            "Hellenic / Greek": [
                ("cycle", "Greek kýklos ('circle, wheel') ← PIE *kʷékʷlos"),
                ("bicycle", "bi- + Greek kýklos ('two wheels')"),
                ("cyclone", "Greek kyklôn ('whirling')"),
                ("encyclopedia", "Greek enkýklios paideía ('all-round education')"),
                ("pole (axis)", "Greek pólos ('pivot, axis') ← PIE *kʷólos"),
                ("polar", "Medieval Latin polāris ← Greek pólos"),
                ("bucolic (cf. -col-)", "Greek boukólos ('cow-tender') ← *gʷou-kʷólos"),
                ("talisman", "Arabic ← Greek télesma ← télos ('turn/completion')"),
            ],
            "Indo-Iranian": [
                ("chakra", "Sanskrit cakra ('wheel, circle') ← PIE *kʷékʷlos"),
            ],
        }),
        ("*sker-", "to cut, shear", {
            "Old English": [
                ("shirt", "OE sċyrte ('short cut garment') ← PGmc *skurtijǭ ← PIE *sker-"),
                ("short", "OE sċeort ('cut off') ← PGmc *skurtaz"),
                ("shear", "OE sċieran ('to cut')"),
                ("share", "OE sċearu ('a cut / portion')"),
                ("shire", "OE sċīr ('administrative division/cut')"),
                ("sharp", "OE sċearp ('cutting')"),
                ("shard", "OE sċeard ('cut fragment')"),
                ("shore", "Middle Low German schore ('cut-off coast')"),
                ("score", "Old Norse skor ('notch cut in a tally stick — 20')"),
            ],
            "Old Norse": [
                ("skirt", "Old Norse skyrta ('shirt/cut garment') — doublet of shirt!"),
                ("scar", "Old Norse skarð ('notch, cut')"),
                ("scrape", "Old Norse skrapa ← PGmc *skrapōną"),
            ],
            "Italic / Latin": [
                ("curt", "Latin curtus ('cut short')"),
                ("curtail", "Old French court + tailler ('cut short')"),
                ("cortex", "Latin cortex ('bark — peeled/cut layer')"),
                ("coriaceous", "Latin corium ('skin, leather')"),
                ("cuirass", "French cuirasse ← Latin corium ('leather armor')"),
                ("scourge", "Old French escorge ← Latin excoriāre ('strip skin')"),
                ("carnivore", "Latin carō, carnis ('cut piece of flesh') + vorāre ← PIE *(s)ker-"),
                ("carnival", "Italian carnevale ← Latin carō ('farewell to flesh')"),
                ("incarnate", "Latin in- + carō ('in the flesh')"),
            ],
        }),
        ("*stéh₂-", "to stand", {
            "Old English": [
                ("stand", "OE standan ← PGmc *standaną ← PIE *stéh₂-"),
                ("stead", "OE stede ('standing place')"),
                ("steady", "OE stede + -y"),
                ("stool", "OE stōl ('standing seat')"),
                ("stall", "OE steall ('standing place for cattle')"),
                ("steed", "OE stēda ('stud horse')"),
                ("understand", "OE understandan ('stand in the midst of')"),
            ],
            "Italic / Latin": [
                ("state", "Latin status ('standing, condition')"),
                ("station", "Latin statiō ('standing place')"),
                ("statue", "Latin statua ('set-up figure')"),
                ("stable", "Latin stabilis ('standing firm')"),
                ("standard", "Old French estandard ('standing banner')"),
                ("constant", "Latin cōnstāns ('standing together')"),
                ("distant", "Latin distāns ('standing apart')"),
                ("instant", "Latin īnstāns ('standing upon / urgent')"),
                ("substance", "Latin substantia ('standing beneath')"),
                ("destiny", "Old French destinee ← Latin dēstināre ('make stand fast')"),
                ("establish", "Old French establir ← Latin stabilīre"),
                ("cost", "Old French coster ← Latin cōnstāre ('stand at a price')"),
                ("rest (remainder)", "French rester ← Latin restāre ('stand back')"),
                ("assist", "Latin assistere ('stand beside')"),
                ("exist", "Latin exsistere ('stand forth / emerge')"),
                ("resist", "Latin resistere ('stand back against')"),
            ],
            "Hellenic / Greek": [
                ("static", "Greek statikós ('causing to stand')"),
                ("ecstasy", "Greek ékstasis ('standing outside oneself')"),
                ("system", "Greek sýstēma ('things standing together')"),
                ("apostasy", "Greek apóstasis ('standing away from')"),
                ("thermostat", "Greek thérmē + statós ('heat-stander')"),
                ("stadium", "Greek stádion ('fixed standing length')"),
            ],
            "Indo-Iranian": [
                ("-stan (e.g. Kazakhstan)", "Persian -stān ('standing place / land') ← PIE *stéh₂-"),
            ],
        }),
        ("*dʰeh₁-", "to set, put, do, make", {
            "Old English": [
                ("do", "OE dōn ← PGmc *dōną ← PIE *dʰeh₁-"),
                ("deed", "OE dǣd ('something done')"),
                ("doom", "OE dōm ('judgment set down')"),
                ("deem", "OE dēman ('set a judgment')"),
                ("-dom (kingdom)", "OE -dōm ('state/condition set')"),
            ],
            "Italic / Latin": [
                ("fact", "Latin factum ('thing done') ← facere ('to do/make')"),
                ("factory", "Latin factōrium ('maker's place')"),
                ("effect", "Latin effectus ('worked out')"),
                ("affect", "Latin affectus ('done to')"),
                ("perfect", "Latin perfectus ('done completely')"),
                ("artifact", "Latin ars + factum ('made by skill')"),
                ("face", "Old French face ← Latin faciēs ('form made')"),
                ("fashion", "Old French façon ← Latin factiō ('a making')"),
                ("feature", "Old French faiture ← Latin factūra ('a making')"),
                ("feat", "Old French fait ← Latin factum ('deed')"),
                ("affair", "Old French à faire ('to do')"),
                ("benefit", "Latin benefactum ('good deed')"),
                ("sacrifice", "Latin sacrificium ('making sacred')"),
                ("office", "Latin officium ← opus + facere ('work-doing')"),
                ("suffice", "Latin sufficere ('put under / supply')"),
            ],
            "Hellenic / Greek": [
                ("theme", "Greek théma ('something placed down') ← títhēmi"),
                ("thesis", "Greek thésis ('a placing / proposition')"),
                ("synthesis", "Greek sýnthesis ('putting together')"),
                ("hypothesis", "Greek hypóthesis ('placing under / foundation')"),
                ("apothecary", "Greek apothḗkē ('storehouse / put-away place')"),
                ("boutique", "French boutique ← Greek apothḗkē ('storehouse')"),
                ("bodega", "Spanish bodega ← Greek apothḗkē ('wine-storehouse')"),
                ("treasure", "Old French tresor ← Greek thēsaurós ('things laid up')"),
            ],
        }),
        ("*weǵʰ-", "to go, transport in a vehicle", {
            "Old English": [
                ("way", "OE weġ ← PGmc *wegaz ← PIE *weǵʰ-"),
                ("wagon", "Dutch wagen ← PGmc *wagnaz ('vehicle')"),
                ("wain", "OE wæġn ('wagon')"),
                ("weigh", "OE wegan ('carry, lift, measure weight')"),
                ("weight", "OE wiht ('carrying load')"),
                ("wiggle", "Middle Low German wiggelen ('move to and fro')"),
            ],
            "Italic / Latin": [
                ("vehicle", "Latin vehiculum ← vehere ('to carry/convey')"),
                ("vector", "Latin vector ('carrier')"),
                ("convection", "Latin cōnvehere ('carry together')"),
                ("vehement", "Latin vehemēns ('carried away in mind')"),
                ("vex", "Latin vexāre ('jolt, shake in transport')"),
                ("via", "Latin via ('way, road') ← *weǵʰ-yā"),
                ("voyage", "Old French voiage ← Latin viāticum ('travel provisions')"),
                ("convoy", "French convoyer ← Latin con- + via ('go along the way')"),
                ("trivial", "Latin triviālis ('of the three-way crossroads / commonplace')"),
                ("deviate", "Latin dēviāre ('turn off the road')"),
                ("obvious", "Latin obvius ('right in the way')"),
                ("previous", "Latin praevius ('going before on the road')"),
            ],
        }),
        ("*deh₃-", "to give", {
            "Italic / Latin": [
                ("data", "Latin data ('things given') ← dare ('to give')"),
                ("date", "French date ← Latin data ('given [at Rome on...]')"),
                ("donate", "Latin dōnāre ← dōnum ('gift')"),
                ("donor", "Anglo-Norman donour ← Latin dōnātor"),
                ("pardon", "Old French pardoner ← Latin per- + dōnāre ('give completely')"),
                ("tradition", "Latin trāditiō ('handing over') ← trāns + dare"),
                ("traitor", "Old French traitor ← Latin trāditor ('one who hands over')"),
                ("betray", "be- + Old French trair ← Latin trādere ('hand over')"),
                ("edit", "Latin ēdere ('give out, publish')"),
                ("add", "Latin addere ('give/put to')"),
                ("render", "Old French rendre ← Latin reddere ('give back')"),
                ("rent", "Old French rente ← Latin reddita ('paid back')"),
                ("dowry", "Old French douaire ← Latin dōs, dōtis ('marriage gift')"),
            ],
            "Hellenic / Greek": [
                ("dose", "Greek dósis ('a giving / portion given')"),
                ("anecdote", "Greek anékdotos ('not given out / unpublished story')"),
                ("antidote", "Greek antídoton ('given against poison')"),
                ("Pandora", "Greek Pandṓra ('all-gifted')"),
                ("Theodore", "Greek Theódōros ('gift of God')"),
            ],
        }),
        ("*sekʷ-", "to follow", {
            "Old English": [
                ("see", "OE sēon ('follow with the eyes') ← PGmc *sehwaną ← PIE *sekʷ-"),
                ("sight", "OE siht ← PGmc *sihtiz"),
                ("say", "OE seċġan ← PGmc *sagjaną ← PIE *sekʷ- ('say/tell')"),
            ],
            "Old Norse": [
                ("saga", "Old Norse saga ('saying, tale') ← PIE *sekʷ- ('say/tell')"),
            ],
            "Italic / Latin": [
                ("sequence", "Latin sequentia ← sequī ('to follow')"),
                ("sequel", "Latin sequēla ('what follows')"),
                ("second", "Latin secundus ('following, next')"),
                ("consequence", "Latin cōnsequentia ('following together')"),
                ("execute", "Latin exsequī ('follow out to the end')"),
                ("persecute", "Latin persequī ('follow relentlessly')"),
                ("prosecute", "Latin prōsequī ('follow forward')"),
                ("pursue", "Anglo-Norman pursiwer ← Latin prōsequī"),
                ("sue", "Anglo-Norman suer ← Latin sequī ('follow in court')"),
                ("suit", "Anglo-Norman siwte ('a following / matching set')"),
                ("suite", "French suite ('a following train')"),
                ("sect", "Latin secta ('way of life followed')"),
                ("social", "Latin sociālis ← socius ('companion / follower')"),
                ("society", "Latin societās ('fellowship')"),
                ("associate", "Latin associāre ('join as companion')"),
                ("ensue", "Old French ensivre ← Latin īnsequī ('follow upon')"),
            ],
        }),
        ("*ten-", "to stretch", {
            "Old English": [
                ("thin", "OE þynne ('stretched thin') ← PGmc *þunnuz ← PIE *tn̥h₂ús"),
            ],
            "Italic / Latin": [
                ("tend", "Old French tendre ← Latin tendere ('to stretch')"),
                ("tension", "Latin tēnsiō ('a stretching')"),
                ("tense", "Latin tēnsus ('stretched tight')"),
                ("tent", "Old French tente ← Latin tenta ('stretched canvas')"),
                ("tendon", "Medieval Latin tendō ← Greek ténōn ('stretched sinew')"),
                ("extend", "Latin extendere ('stretch out')"),
                ("intend", "Latin intendere ('stretch the mind toward')"),
                ("attend", "Old French atendre ← Latin attendere ('stretch ears toward')"),
                ("pretend", "Latin praetendere ('stretch before as a veil')"),
                ("contend", "Latin contendere ('stretch against')"),
                ("intense", "Latin intēnsus ('stretched tight')"),
                ("tender", "Old French tendre ← Latin tener ('soft, thin')"),
                ("tenuous", "Latin tenuis ('thin, slender')"),
                ("attenuate", "Latin attenuāre ('make thin')"),
            ],
            "Hellenic / Greek": [
                ("tone", "Greek tónos ('stretching of a string, pitch')"),
                ("tune", "variant of tone ← Greek tónos"),
                ("tonic", "Greek tonikós ('of stretching/tension')"),
                ("monotone", "Greek mónos + tónos ('one pitch')"),
                ("hypotenuse", "Greek hypoteínousa ('line stretched underneath')"),
                ("tetanus", "Greek tétanos ('muscular stretching/spasm')"),
            ],
        }),
        ("*teks-", "to weave, fabricate, build", {
            "Italic / Latin": [
                ("text", "Latin textus ('woven fabric of words') ← texere ('to weave')"),
                ("textile", "Latin textilis ('woven')"),
                ("texture", "Latin textūra ('weaving, structure')"),
                ("context", "Latin contextus ('woven together')"),
                ("pretext", "Latin praetextus ('woven in front as a cover')"),
                ("subtle", "Old French soutil ← Latin subtīlis ('finely woven under the warp')"),
                ("tissue", "Old French tissu ('woven cloth') ← Latin texere"),
                ("toilet", "French toilette ('little woven cloth')"),
            ],
            "Hellenic / Greek": [
                ("technique", "French ← Greek tékhnē ('craft, art of making')"),
                ("technology", "Greek tékhnē ('craft') + -logía"),
                ("architect", "Greek arkhitéktōn ('chief builder') ← téktōn"),
                ("tectonic", "Greek tektonikós ('pertaining to building')"),
            ],
            "Dutch / German": [
                ("dachshund", "German Dachs ('badger — burrow-builder') ← PGmc *þahsuz ← PIE *teks-"),
            ],
        }),
        ("*pleh₁-", "to fill", {
            "Old English": [
                ("full", "OE full ← PGmc *fullaz ← PIE *pl̥h₁nós"),
                ("fill", "OE fyllan ← PGmc *fullijaną"),
                ("folk", "OE folc ('crowd/multitude') ← PGmc *fulką"),
            ],
            "Italic / Latin": [
                ("plenty", "Old French plenté ← Latin plēnitās ('fullness')"),
                ("complete", "Latin complētus ('filled up')"),
                ("deplete", "Latin dēplēre ('empty out')"),
                ("supply", "Old French sopleier ← Latin supplēre ('fill up')"),
                ("supplement", "Latin supplēmentum ('something that fills up')"),
                ("accomplish", "Old French acomplir ← Latin ad- + complēre"),
                ("plural", "Latin plūrālis ← plūs ('more')"),
                ("plus", "Latin plūs ('more')"),
                ("surplus", "Old French surplus ('over-more')"),
                ("public / people", "Latin populus / plēbs ('multitude')"),
                ("plebeian", "Latin plēbēius ← plēbs ('the common crowd')"),
            ],
            "Hellenic / Greek": [
                ("poly- / polygon", "Greek polýs ('many') + gōnía"),
                ("plethora", "Greek plēthṓrā ('fullness, excess')"),
                ("pleistocene", "Greek pleîstos ('most') + kainós ('new')"),
            ],
        }),
        ("*sed-", "to sit", {
            "Old English": [
                ("sit", "OE sittan ← PGmc *sitjaną ← PIE *sed-"),
                ("set", "OE settan ('cause to sit')"),
                ("settle", "OE setlan ('place to sit')"),
                ("saddle", "OE sadol ('riding seat')"),
                ("nest", "OE nest ← PIE *ni-sd-os ('down-sitting place')"),
            ],
            "Old Norse": [
                ("seat", "Old Norse sæti ← PGmc *sētą"),
            ],
            "Italic / Latin": [
                ("sedentary", "Latin sedentārius ← sedēre ('to sit')"),
                ("sediment", "Latin sedimentum ('settling down')"),
                ("sedate", "Latin sēdātus ('settled, calm')"),
                ("session", "Latin sessiō ('a sitting')"),
                ("preside", "Latin praesidēre ('sit before / guard')"),
                ("president", "Latin praesidēns ('one who sits in front')"),
                ("reside", "Latin residēre ('sit back / remain')"),
                ("obsess", "Latin obsidēre ('sit against / besiege')"),
                ("siege", "Old French sege ('seat / sitting around a city')"),
                ("assess", "Latin assidēre ('sit beside a judge to fix tax')"),
                ("subsidy", "Latin subsidium ('reserve troops sitting behind')"),
                ("niche", "French niche ← Italian nicchia ← *nīdiculāre ('nest')"),
            ],
            "Hellenic / Greek": [
                ("cathedral", "Greek kathédra ('seat down / bishop's chair')"),
                ("chair", "Old French chaiere ← Latin cathedra ← Greek kathédra"),
                ("polyhedron", "Greek polýs + hédra ('many-seated / many-faced')"),
                ("Sanhedrin", "Hebrew ← Greek synédrion ('sitting together')"),
            ],
        }),
    ],
    "Mind & Speech": [
        ("*ǵneh₃-", "to know", {
            "Old English": [
                ("know", "OE cnāwan ← PGmc *knēaną ← PIE *ǵneh₃-"),
                ("can", "OE cann ('know how to') ← PGmc *kunnaną"),
                ("cunning", "OE cunnende ('knowing, skillful')"),
                ("uncouth", "OE uncūþ ('unknown, unfamiliar')"),
                ("ken", "OE cennan ('make known')"),
            ],
            "Italic / Latin": [
                ("note", "Latin nota ('mark by which a thing is known')"),
                ("notice", "Latin nōtitia ('a being known')"),
                ("noble", "Latin nōbilis ('well-known, renowned')"),
                ("notorious", "Medieval Latin nōtōrius ('widely known')"),
                ("ignore", "Latin ignōrāre ('not to know') ← in- + *gnō-"),
                ("ignorant", "Latin ignōrāns ('not knowing')"),
                ("cognition", "Latin cognitiō ('getting to know')"),
                ("recognize", "Latin recognōscere ('know again')"),
                ("incognito", "Italian incognito ← Latin incognitus ('unknown')"),
                ("acquaint", "Old French acointier ← Latin adcognitāre"),
                ("quaint", "Old French cointe ← Latin cognitus ('well-known, clever')"),
                ("narrate", "Latin nārrāre ← *gnārus ('knowing / telling')"),
            ],
            "Hellenic / Greek": [
                ("agnostic", "Greek a- + gnōstikós ('not knowing')"),
                ("diagnose", "Greek diá + gignṓskein ('know thoroughly / apart')"),
                ("prognosis", "Greek pró + gnôsis ('knowing beforehand')"),
                ("gnome (maxim)", "Greek gnṓmē ('thought, judgment')"),
                ("physiognomy", "Greek phýsis + gnṓmē ('judging nature')"),
            ],
        }),
        ("*weyd-", "to see, to know", {
            "Old English": [
                ("wise", "OE wīs ← PGmc *wīsaz ('knowing') ← PIE *weyd-"),
                ("wisdom", "OE wīsdōm ('state of knowing')"),
                ("wit", "OE witt ('knowledge, mind')"),
                ("witness", "OE witnes ('one who has seen/known')"),
                ("twit", "OE ætwītan ('reproach')"),
            ],
            "Italic / Latin": [
                ("video", "Latin videō ('I see')"),
                ("vision", "Latin vīsiō ('sight')"),
                ("visible", "Latin vīsibilis ('able to be seen')"),
                ("visit", "Latin vīsitāre ('go to see')"),
                ("evident", "Latin ēvidēns ('clearly seen')"),
                ("provide", "Latin prōvidēre ('see ahead')"),
                ("prudent", "Latin prūdēns ← prōvidēns ('foreseeing')"),
                ("advise", "Old French aviser ← Latin ad- + vidēre ('view')"),
                ("review", "French revoir ← Latin revidēre ('see again')"),
                ("view", "Old French veue ← Latin vidēre"),
                ("survey", "Anglo-Norman surveier ← Latin super- + vidēre ('oversee')"),
                ("envy", "Old French envie ← Latin invidia ('looking upon with malice')"),
                ("improvise", "Italian improvvisare ← Latin imprōvīsus ('unforeseen')"),
            ],
            "Hellenic / Greek": [
                ("idea", "Greek idéa ('form, appearance seen') ← *wid-es-"),
                ("ideal", "Late Latin ideālis ← Greek idéa"),
                ("idol", "Greek eídōlon ('image, phantom seen')"),
                ("idyll", "Greek eidýllion ('little picture')"),
                ("kaleidoscope", "Greek kalós + eîdos ('beautiful form') + skopeîn"),
                ("history", "Greek historía ('inquiry by an eyewitness') ← *wid-tor-"),
                ("story", "Old French estoire ← Latin historia ← Greek historía"),
                ("Hades", "Greek Hāídēs ← *n̥-wid- ('the Unseen')"),
            ],
            "Indo-Iranian": [
                ("Veda", "Sanskrit véda ('sacred knowledge') ← PIE *wóyde"),
                ("Ayurveda", "Sanskrit āyus ('life') + veda ('knowledge')"),
            ],
            "Old French / Norman": [
                ("guide", "Old French guier ← PGmc *wītaną ('show the way')"),
                ("guise", "Old French guise ← PGmc *wīsō ('manner, way')"),
            ],
        }),
        ("*men-", "to think, remember, mind", {
            "Old English": [
                ("mind", "OE gemynd ('memory, thought') ← PGmc *gamundiz ← PIE *mn̥tís"),
                ("mean (intend)", "OE mǣnan ← PGmc *mainijaną"),
            ],
            "Italic / Latin": [
                ("mental", "Late Latin mentālis ← mēns, mentis ('mind')"),
                ("mention", "Latin mentiō ('calling to mind')"),
                ("memory", "Latin memoria ← memor ('mindful')"),
                ("comment", "Latin commentum ('contrivance of mind')"),
                ("monument", "Latin monumentum ('something that reminds') ← monēre"),
                ("monitor", "Latin monitor ('one who reminds/warns')"),
                ("monster", "Old French monstre ← Latin mōnstrum ('divine warning/omen')"),
                ("demonstrate", "Latin dēmōnstrāre ('point out clearly')"),
                ("money", "Old French monoie ← Latin Monēta ('Juno the Warner', whose temple minted coins)"),
                ("mint (coin)", "OE mynet ← Latin Monēta"),
                ("summon", "Old French somondre ← Latin sub- + monēre ('warn privately')"),
                ("dementia", "Latin dēmentia ('out of one's mind')"),
            ],
            "Hellenic / Greek": [
                ("mania", "Greek manía ('madness, inspired frenzy')"),
                ("mnemonic", "Greek mnēmonikós ('of memory')"),
                ("amnesia", "Greek amnēsía ('forgetfulness')"),
                ("amnesty", "Greek amnēstía ('forgetting past offenses')"),
                ("mentor", "Greek Méntōr ('adviser, thinker' in the Odyssey)"),
                ("maenad", "Greek mainás ('frenzied woman')"),
                ("music", "Greek mousikḗ ← Moûsa ('Muse — mind/reminder')"),
                ("museum", "Greek mouseîon ('temple of the Muses')"),
                ("mosaic", "Greek mouseîos ('of the Muses')"),
            ],
            "Indo-Iranian": [
                ("mantra", "Sanskrit mántra ('instrument of thought / sacred chant') ← PIE *mén-trom"),
                ("mandarin", "Portuguese mandarim ← Malay menteri ← Sanskrit mantrin ('counselor/thinker')"),
            ],
        }),
        ("*wekʷ-", "to speak, voice", {
            "Italic / Latin": [
                ("voice", "Old French vois ← Latin vōx, vōcis ← PIE *wṓkʷs"),
                ("vocal", "Latin vōcālis ← vōx"),
                ("vowel", "Old French vouel ← Latin vōcālis ('voiced sound')"),
                ("vocabulary", "Medieval Latin vocābulārium ← vocāre ('to call')"),
                ("vocation", "Latin vocātiō ('a calling')"),
                ("advocate", "Latin advocāre ('call to one's side')"),
                ("invoke", "Latin invocāre ('call upon')"),
                ("provoke", "Latin prōvocāre ('call forth')"),
                ("evoke", "Latin ēvocāre ('call out')"),
                ("revoke", "Latin revocāre ('call back')"),
                ("vouch", "Old French vochier ← Latin vocāre ('call as witness')"),
                ("equivocal", "Latin aequus + vōx ('equal voice / ambiguous')"),
            ],
            "Hellenic / Greek": [
                ("epic", "Greek epikós ← épos ('word, song, story') ← *wékʷos"),
            ],
        }),
        ("*lewk-", "light, brightness, to shine", {
            "Old English": [
                ("light", "OE lēoht ← PGmc *leuhtą ← PIE *lewk-"),
                ("lightning", "ME lightnen ← OE lēoht"),
            ],
            "Italic / Latin": [
                ("lucid", "Latin lūcidus ← lūx, lūcis ('light')"),
                ("translucent", "Latin trānslūcēns ('shining through')"),
                ("illuminate", "Latin illūmināre ← lūmen ('light')"),
                ("luminous", "Latin lūminōsus ← lūmen"),
                ("lunar", "Latin lūnāris ← lūna ('the shining one / moon') ← *lewk-snā"),
                ("lunatic", "Latin lūnāticus ('moon-struck')"),
                ("luster", "French lustre ← Latin lūstrāre ('illuminate')"),
                ("illustrate", "Latin illūstrāre ('light up')"),
                ("elucidate", "Late Latin ēlūcidāre ('bring into light')"),
            ],
            "Hellenic / Greek": [
                ("lynx", "Greek lýnx ('shining-eyed wildcat') ← PIE *luḱ-"),
                ("leukemia", "Greek leukós ('white/bright') + haîma ('blood')"),
                ("leukocyte", "Greek leukós ('white') + kýtos ('cell')"),
            ],
        }),
        ("*leǵ-", "to collect, gather, speak, read", {
            "Italic / Latin": [
                ("collect", "Latin colligere ('gather together') ← legere"),
                ("select", "Latin sēligere ('gather apart / choose')"),
                ("elect", "Latin ēligere ('pick out')"),
                ("elegant", "Latin ēlegāns ('carefully chosen')"),
                ("eligible", "Late Latin ēligibilis ('fit to be chosen')"),
                ("intellect", "Latin intellēctus ← intellegere ('choose between / understand')"),
                ("intelligent", "Latin intellegēns ('understanding')"),
                ("neglect", "Latin neglegere ('not pick up')"),
                ("diligent", "Latin dīligēns ('choosing carefully / loving')"),
                ("lecture", "Medieval Latin lēctūra ('a reading') ← legere"),
                ("legend", "Medieval Latin legenda ('things to be read')"),
                ("legible", "Late Latin legibilis ('readable')"),
                ("lesson", "Old French leçon ← Latin lēctiō ('a reading')"),
                ("legion", "Latin legiō ('a levy / gathering of soldiers')"),
                ("coil", "Old French coillir ← Latin colligere ('gather up')"),
                ("cull", "Old French coillir ('pick out')"),
                ("legal", "Latin lēgālis ← lēx, lēgis ('law — collection of rules')"),
                ("loyal", "Old French loial ← Latin lēgālis ('lawful, faithful')"),
                ("privilege", "Latin prīvilēgium ('private law')"),
            ],
            "Hellenic / Greek": [
                ("logic", "Greek logikḗ ← lógos ('word, reason, gathering of thoughts')"),
                ("dialogue", "Greek diálogos ('speaking across')"),
                ("prologue", "Greek prólogos ('foreword')"),
                ("catalog", "Greek katálogos ('a counting/listing down')"),
                ("analogy", "Greek analogía ('proportion, according to ratio')"),
                ("apology", "Greek apología ('speaking in defense')"),
                ("lexicon", "Greek lexikón ← léxis ('word, speech')"),
                ("dyslexia", "Greek dys- + léxis ('difficulty with words')"),
                ("dialect", "Greek diálektos ('way of speaking')"),
                ("eclectic", "Greek eklektikós ('picking out the best')"),
            ],
        }),
        ("*spek-", "to observe, look closely", {
            "Old French / Norman": [
                ("spy", "Old French espier ← PGmc *spehōną ← PIE *spek-"),
                ("espionage", "French espionnage ← PGmc *spehōną"),
            ],
            "Italic / Latin": [
                ("inspect", "Latin īnspicere ('look into') ← specere"),
                ("respect", "Latin respicere ('look back at / regard')"),
                ("expect", "Latin exspectāre ('look out for')"),
                ("suspect", "Latin suspicere ('look up from under / mistrust')"),
                ("aspect", "Latin aspectus ('a looking at')"),
                ("prospect", "Latin prōspectus ('a looking forward')"),
                ("perspective", "Medieval Latin perspectīva ('seeing through')"),
                ("spectacle", "Latin spectāculum ('a show to watch')"),
                ("spectator", "Latin spectātor ('watcher')"),
                ("spectrum", "Latin spectrum ('image, apparition')"),
                ("species", "Latin speciēs ('outward appearance, kind')"),
                ("special", "Latin speciālis ← speciēs"),
                ("spice", "Old French espice ← Latin speciēs ('kinds of wares')"),
                ("specimen", "Latin specimen ('example to look at')"),
                ("specific", "Late Latin specificus ('making a kind')"),
                ("despise", "Old French despire ← Latin dēspicere ('look down on')"),
                ("despite", "Old French despit ← Latin dēspectus ('looking down')"),
                ("frontispiece", "Latin frontispicium ('view of the front')"),
            ],
            "Hellenic / Greek": [
                ("scope", "Italian scopo ← Greek skopós ('watcher, aim') ← *spek- (metathesis)"),
                ("telescope", "Greek tēle- ('far') + skopeîn ('look')"),
                ("microscope", "Greek mikrós + skopeîn ('look at small')"),
                ("horoscope", "Greek hṓrā ('hour') + skopeîn"),
                ("skeptic", "Greek skeptikós ('inquiring, looking carefully')"),
                ("bishop", "OE bisċop ← Greek epískopos ('overseer')"),
                ("episcopal", "Greek epískopos ('overseer / bishop')"),
            ],
        }),
        ("*med-", "to take appropriate measures, heal, advise", {
            "Old English": [
                ("mete (out)", "OE metan ('to measure') ← PGmc *metaną ← PIE *med-"),
                ("empty", "OE ǣmettiġ ('at leisure / unmeasured')"),
            ],
            "Italic / Latin": [
                ("medicine", "Latin medicīna ← medicus ('healer — one who measures remedies')"),
                ("remedy", "Latin remedium ('healing back')"),
                ("meditate", "Latin meditārī ('ponder, measure in mind')"),
                ("mode", "Latin modus ('measure, manner')"),
                ("model", "Italian modello ← Latin modulus ('small measure')"),
                ("modern", "Late Latin modernus ← modo ('just now / to measure')"),
                ("modest", "Latin modestus ('keeping due measure')"),
                ("modify", "Latin modificāre ('set a measure')"),
                ("moderate", "Latin moderātus ('kept within measure')"),
                ("accommodate", "Latin accommodāre ('fit to measure')"),
                ("commodity", "Latin commoditās ('due measure / convenience')"),
                ("mood (grammar)", "variant of mode ← Latin modus"),
            ],
            "Hellenic / Greek": [
                ("Medusa", "Greek Médousa ('guardian, ruler') ← médein"),
            ],
        }),
        ("*deyk-", "to show, point out, pronounce solemnly", {
            "Old English": [
                ("teach", "OE tǣċan ('show, instruct') ← PGmc *taikijaną ← PIE *deyk-"),
                ("token", "OE tācn ('sign, mark pointed out') ← PGmc *taikną"),
            ],
            "Italic / Latin": [
                ("dictate", "Latin dictāre ← dīcere ('say, point out')"),
                ("dictionary", "Medieval Latin dictiōnārium ('word-book')"),
                ("predict", "Latin praedīcere ('say beforehand')"),
                ("verdict", "Anglo-Norman verdit ← Latin vērum dictum ('true saying')"),
                ("contradict", "Latin contrādīcere ('speak against')"),
                ("indicate", "Latin indicāre ('point out')"),
                ("index", "Latin index ('forefinger, pointer')"),
                ("judge", "Old French juge ← Latin iūdex ('law-speaker')"),
                ("prejudice", "Latin praeiūdicium ('prior judgment')"),
                ("condition", "Latin condiciō ('agreement spoken together')"),
                ("addict", "Latin addīcere ('assign/devote by decree')"),
                ("ditto", "Italian detto ← Latin dictum ('already said')"),
                ("ditty", "Old French ditié ← Latin dictātum ('composed words')"),
                ("digit", "Latin digitus ('finger — pointer')"),
            ],
            "Hellenic / Greek": [
                ("paradigm", "Greek parádeigma ('pattern shown side by side') ← deíknymi"),
                ("policy / syndic", "Greek sýndikos ('advocate') ← díkē ('custom/justice')"),
                ("theodicy", "Greek theós + díkē ('justice of God')"),
            ],
        }),
        ("*bʰeh₂-", "to speak", {
            "Old English": [
                ("ban", "OE bannan ('proclaim, summon') ← PGmc *bannaną ← PIE *bʰeh₂-"),
                ("abandon", "Old French abandoner ← à bandon ('to someone's decree/ban')"),
                ("bandit", "Italian bandito ('banned/outlawed man')"),
                ("contraband", "Italian contrabbando ('against the proclamation')"),
            ],
            "Italic / Latin": [
                ("fame", "Latin fāma ('talk, report, renown') ← fārī ('to speak')"),
                ("famous", "Latin fāmōsus ← fāma"),
                ("fable", "Latin fābula ('story told')"),
                ("fabulous", "Latin fābulōsus ('celebrated in fable')"),
                ("fate", "Latin fātum ('that which has been spoken by the gods')"),
                ("fatal", "Latin fātālis ← fātum"),
                ("fairy", "Old French faerie ← Latin fāta ('the Fates')"),
                ("infant", "Latin īnfāns ('unable to speak')"),
                ("infantry", "Italian infanteria ('youths / foot soldiers')"),
                ("preface", "Latin praefātiō ('a speaking beforehand')"),
                ("confess", "Latin cōnfitērī ('acknowledge fully')"),
                ("profess", "Latin profitērī ('declare publicly')"),
                ("professor", "Latin professor ('public teacher/declarer')"),
                ("affable", "Latin affābilis ('easy to speak to')"),
                ("ineffable", "Latin ineffābilis ('unspeakable')"),
            ],
            "Hellenic / Greek": [
                ("prophet", "Greek prophḗtēs ('one who speaks for a god') ← phánai"),
                ("euphemism", "Greek euphēmismós ('speaking well / fair words')"),
                ("blasphemy", "Greek blasphēmía ('evil-speaking')"),
                ("aphasia", "Greek aphasía ('speechlessness')"),
                ("phone", "Greek phōnḗ ('sound, voice')"),
                ("symphony", "Greek symphōnía ('sounding together')"),
                ("telephone", "Greek tēle- + phōnḗ ('far-voice')"),
                ("anthem", "OE antefn ← Greek antíphōna ('answering voice')"),
            ],
        }),
        ("*bʰewdʰ-", "to be awake, be aware", {
            "Old English": [
                ("bid", "OE bēodan ('command, offer') ← PGmc *beudaną ← PIE *bʰewdʰ-"),
                ("forbid", "OE forbēodan ('command against')"),
                ("bode", "OE bodian ('announce, portend')"),
            ],
            "Old Norse": [
                ("ombudsman", "Swedish ← Old Norse umboð ('commission/command')"),
            ],
            "Indo-Iranian": [
                ("Buddha", "Sanskrit buddha ('the Awakened One') ← PIE *bʰudʰtós"),
                ("bodhisattva", "Sanskrit bodhi ('awakening') + sattva ('being')"),
            ],
        }),
    ],
}


class Node:
    __slots__ = ("name", "rank", "color_idx", "gloss", "children", "leaf_count")

    def __init__(self, name: str, rank: str, color_idx: int, gloss: str = "") -> None:
        self.name = name
        self.rank = rank
        self.color_idx = color_idx
        self.gloss = gloss
        self.children: list[Node] = []
        self.leaf_count = 0


def balance_polytomies(node: Node, max_children: int = 6) -> None:
    for ch in node.children:
        balance_polytomies(ch, max_children)
    if len(node.children) <= max_children:
        node.children.sort(key=lambda c: (-c.leaf_count, c.name))
        return

    def subdivide(items: list[Node]) -> list[Node]:
        if len(items) <= max_children:
            items.sort(key=lambda c: (-c.leaf_count, c.name))
            return items
        items.sort(key=lambda c: (-c.leaf_count, c.name))
        k = min(max_children, max(2, round(math.pow(len(items), 1 / max(2, math.ceil(math.log(len(items), max_children)))))))
        k = max(2, min(max_children, k))
        buckets: list[list[Node]] = [[] for _ in range(k)]
        loads = [0] * k
        for item in items:
            best = min(range(k), key=lambda idx: (loads[idx], len(buckets[idx])))
            buckets[best].append(item)
            loads[best] += item.leaf_count
        out: list[Node] = []
        for b in buckets:
            if not b:
                continue
            if len(b) == 1:
                out.append(b[0])
            else:
                b.sort(key=lambda c: (-c.leaf_count, c.name))
                grp = Node("", "group", b[0].color_idx)
                grp.children = subdivide(b)
                grp.leaf_count = sum(c.leaf_count for c in grp.children)
                out.append(grp)
        out.sort(key=lambda c: (-c.leaf_count, c.name))
        return out

    node.children = subdivide(node.children)


def main() -> None:
    root = Node(
        "Proto-Indo-European",
        "proto-language",
        7,
        "Reconstructed ancestral language (~4500–2500 BCE) behind English, Latin, Greek, Celtic, Slavic & Sanskrit cognates",
    )

    seen_words: set[str] = set()
    root_count = 0

    for domain_name, pie_entries in ETYMOLOGY_DATA.items():
        dom_node = Node(domain_name, "domain", 6, f"Semantic domain of Proto-Indo-European roots ({domain_name})")
        for pie_root, meaning, branches in pie_entries:
            root_node = Node(
                f"{pie_root} ('{meaning}')",
                "PIE root",
                6,
                f"Proto-Indo-European root {pie_root} meaning '{meaning}' (~4000 BCE)",
            )
            for branch_name, words in branches.items():
                col = BRANCH_COLOR.get(branch_name, 6)
                br_node = Node(branch_name, "branch", col, f"{branch_name} descendants of PIE {pie_root} ('{meaning}')")
                for word, gloss in words:
                    if not word or "?" in word or "skip" in gloss.lower():
                        continue
                    clean_w = word.strip()
                    if clean_w.lower() in seen_words:
                        continue
                    seen_words.add(clean_w.lower())
                    leaf = Node(clean_w, "word", col, gloss)
                    br_node.children.append(leaf)
                if br_node.children:
                    root_node.children.append(br_node)
            if root_node.children:
                dom_node.children.append(root_node)
                root_count += 1
        if dom_node.children:
            root.children.append(dom_node)

    def calc_counts(n: Node) -> int:
        if not n.children:
            n.leaf_count = 1
            return 1
        n.leaf_count = sum(calc_counts(ch) for ch in n.children)
        return n.leaf_count

    calc_counts(root)
    balance_polytomies(root, max_children=6)

    names: list[str] = []
    ranks: list[str] = []
    parents: list[int] = []
    leaf_counts: list[int] = []
    colors: list[int] = []
    glosses: list[str] = []

    def walk(n: Node, parent_idx: int) -> None:
        my_idx = len(names)
        names.append(n.name)
        ranks.append(n.rank)
        parents.append(parent_idx)
        leaf_counts.append(n.leaf_count)
        colors.append(n.color_idx)
        glosses.append(n.gloss)
        for ch in n.children:
            walk(ch, my_idx)

    walk(root, -1)

    payload = {
        "title": "English Etymology — PIE Roots & Cognates",
        "source": "Proto-Indo-European root-to-cognate lineage (Watkins / OED / Wiktionary)",
        "unitLabel": "words",
        "distanceUnit": "none",
        "hasRealDates": False,
        "speciesCount": root.leaf_count,
        "nodeCount": len(names),
        "palette": PALETTE,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": leaf_counts,
        "colors": colors,
        "glosses": glosses,
    }

    OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_FILE, "w", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"))

    size_kb = OUT_FILE.stat().st_size / 1024
    print(f"Wrote {OUT_FILE} ({size_kb:.1f} KB, {root_count} PIE roots, {payload['speciesCount']} English cognates, {payload['nodeCount']} total nodes)")


if __name__ == "__main__":
    main()
