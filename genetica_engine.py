"""
Motor genético modular del Simulador Digital de Herencia Genética.
Modos: cálculo teórico exacto (Punnett) y simulación estocástica.
"""

from __future__ import annotations
import random
from collections import Counter, defaultdict
from functools import reduce
from itertools import product
from math import gcd
from typing import Any, Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Utilidades generales
# ---------------------------------------------------------------------------

def normalizar_alelo(a: str) -> str:
    return a.strip()


def separar_genotipo(geno: str) -> List[str]:
    """Convierte un genotipo como 'AaBb', 'IAIB' o "C'C" en lista de alelos."""
    geno = geno.replace(" ", "")
    if not geno:
        return []

    abo_map = {
        "IAIA": ["IA", "IA"],
        "IBIB": ["IB", "IB"],
        "IAi": ["IA", "i"],
        "iIA": ["IA", "i"],
        "IBi": ["IB", "i"],
        "iIB": ["IB", "i"],
        "IAIB": ["IA", "IB"],
        "IBIA": ["IA", "IB"],
        "ii": ["i", "i"],
    }
    if geno in abo_map:
        return abo_map[geno]

    alelos: List[str] = []
    i = 0
    while i < len(geno):
        if geno[i] == "X" and i + 2 < len(geno) and geno[i + 1] == "^":
            alelo = geno[i : i + 3]
            i += 3
            if i < len(geno) and geno[i] in ("'", "’"):
                alelo += "'"
                i += 1
            alelos.append(alelo)
            continue

        if geno[i] == "X" and i + 1 < len(geno) and geno[i + 1].isalpha() and geno[i + 1] != "Y":
            alelo = geno[i : i + 2]
            i += 2
            if i < len(geno) and geno[i] in ("'", "’"):
                alelo += "'"
                i += 1
            alelos.append(alelo)
            continue

        alelo = geno[i]
        i += 1
        while i < len(geno) and geno[i] in ("'", "’"):
            alelo += "'"
            i += 1
        alelos.append(alelo)

    return alelos


def generar_gametos(genotipo: str, loci: Optional[List[str]] = None) -> List[str]:
    """Genera todos los gametos posibles por segregación independiente."""
    alelos = separar_genotipo(genotipo)
    if not alelos:
        return [""]

    if any(a in ("IA", "IB", "i") for a in alelos):
        return sorted(set(alelos))

    pares: List[List[str]] = []
    i = 0
    while i < len(alelos):
        if i + 1 < len(alelos):
            pares.append([alelos[i], alelos[i + 1]])
            i += 2
        else:
            pares.append([alelos[i]])
            i += 1

    gametos = ["".join(combo) for combo in product(*pares)]
    return sorted(set(gametos))


def _clave_alelo(a: str) -> Tuple[str, int, str]:
    """Clave de orden para mantener alelos como C' juntos y dominantes primero."""
    base_limpia = a.replace("^", "").replace("'", "").replace("’", "")
    letra_base = base_limpia[-1].upper() if base_limpia else a.upper()
    tiene_prima = 1 if ("'" in a or "’" in a) else 0
    es_minuscula = 1 if (not a.startswith("X") and base_limpia.islower()) else 0
    return (letra_base, es_minuscula, f"{tiene_prima}_{a}")


def combinar_gametos(g1: str, g2: str) -> str:
    """Combina dos gametos en un genotipo normalizado sin romper alelos."""
    alelos = separar_genotipo(g1) + separar_genotipo(g2)

    if any(a in ("IA", "IB", "i") for a in alelos):
        orden = {"IA": 0, "IB": 1, "i": 2}
        validos = [a if a in orden else "i" for a in alelos]
        validos.sort(key=lambda x: orden[x])
        return "".join(validos[:2])

    loci: Dict[str, List[str]] = defaultdict(list)
    for a in alelos:
        if a == "Y":
            loci["Y"].append("Y")
            continue
        limpia = a.replace("X", "").replace("^", "").replace("'", "").replace("’", "")
        clave_locus = limpia.upper() if limpia else a.upper()
        loci[clave_locus].append(a)

    partes: List[str] = []
    for clave in sorted(loci.keys()):
        grupo = sorted(loci[clave], key=_clave_alelo)
        partes.extend(grupo)

    return "".join(partes)


def _es_alelo_dominante(alelo: str) -> bool:
    if alelo in ("IA", "IB"):
        return True
    if alelo == "i":
        return False
    limpia = alelo.replace("X", "").replace("^", "").replace("'", "").replace("’", "")
    if not limpia:
        return False
    if "'" in alelo or "’" in alelo:
        return True
    return limpia[0].isupper()


def clasificar_cigocidad(genotipo: str) -> str:
    """Clasifica un genotipo simple (un locus) según su cigocidad y dominancia."""
    alelos = separar_genotipo(genotipo)
    if not alelos:
        return "No definido"
    if len(alelos) > 2:
        return "Multilocus (varios pares)"
    if len(alelos) == 1:
        return "Hemizigoto"

    a1, a2 = alelos[0], alelos[1]
    if a1 == a2:
        if _es_alelo_dominante(a1):
            return "Homocigoto dominante"
        return "Homocigoto recesivo"
    return "Heterocigoto"


# ---------------------------------------------------------------------------
# Fenotipos y dominancia
# ---------------------------------------------------------------------------

class TraitDefinition:
    """Define cómo se interpreta un genotipo para un rasgo concreto."""

    def __init__(
        self,
        nombre: str,
        tipo: str,  # mendeliano, intermedio, codominante, abo, x_ligado, sexo_influido
        alelos: List[str],
        fenotipos: Dict[str, str],
        dominancia: Optional[Dict[str, str]] = None,
        cromosoma: str = "autosoma",
        descripcion_alelos: Optional[Dict[str, str]] = None,
    ):
        self.nombre = nombre
        self.tipo = tipo
        self.alelos = alelos
        self.fenotipos = fenotipos
        self.dominancia = dominancia or {}
        self.cromosoma = cromosoma
        self.descripcion_alelos = descripcion_alelos or {}


def fenotipo_desde_genotipo(
    genotipo: str,
    trait: TraitDefinition,
    sexo: str = "XX",
    factor_ambiental: float = 1.0,
) -> str:
    """Determina el fenotipo a partir del genotipo, sexo y factor ambiental."""
    g = genotipo.replace(" ", "")
    if trait.tipo == "abo":
        return _fenotipo_abo(g)
    if trait.tipo == "x_ligado":
        return _fenotipo_x_ligado(g, sexo, trait)
    if trait.tipo == "sexo_influido":
        return _fenotipo_sexo_influido(g, sexo, trait)
    if trait.tipo == "intermedio":
        return _fenotipo_intermedio(g, trait)
    if trait.tipo == "codominante":
        return _fenotipo_codominante(g, trait)
    return _fenotipo_mendeliano(g, trait, factor_ambiental)


def _fenotipo_mendeliano(g: str, trait: TraitDefinition, factor: float) -> str:
    if g in trait.fenotipos:
        base = trait.fenotipos[g]
    else:
        alelos = separar_genotipo(g)
        dominante = next((a for a in alelos if a.isupper()), None)
        if dominante:
            base = trait.fenotipos.get(
                dominante + dominante.lower(),
                trait.fenotipos.get(dominante * 2, "Desconocido"),
            )
        else:
            base = trait.fenotipos.get(g, "Recesivo")

    if factor < 0.3:
        return f"{base} (modificado por ambiente)"
    if factor > 1.5:
        return f"{base} (expresión potenciada)"
    return base


def _fenotipo_intermedio(g: str, trait: TraitDefinition) -> str:
    if g in trait.fenotipos:
        return trait.fenotipos[g]
    alelos = separar_genotipo(g)
    if len(set(alelos)) == 1:
        return trait.fenotipos.get(g, "Homocigoto")
    return trait.fenotipos.get("heterocigoto", "Intermedio")


def _fenotipo_codominante(g: str, trait: TraitDefinition) -> str:
    if g in trait.fenotipos:
        return trait.fenotipos[g]
    alelos = separar_genotipo(g)
    if len(set(alelos)) == 2:
        return trait.fenotipos.get("codominante", "Codominante")
    return trait.fenotipos.get(g, "Homocigoto")


def _fenotipo_abo(g: str) -> str:
    if g in ("IAIA", "IAi"):
        return "Grupo A"
    if g in ("IBIB", "IBi"):
        return "Grupo B"
    if g == "IAIB":
        return "Grupo AB"
    if g == "ii":
        return "Grupo O"
    return "Desconocido"


def _es_sexo_masculino(sexo: str) -> bool:
    return sexo.strip().upper() in ("XY", "Y", "MACHO", "HOMBRE", "MALE", "M")


def _fenotipo_x_ligado(g: str, sexo: str, trait: TraitDefinition) -> str:
    es_hombre = _es_sexo_masculino(sexo) or ("Y" in g)
    alelos = separar_genotipo(g)

    if es_hombre:
        tiene_dominante = any(
            (a in ("XA", "X^A", "XN", "X^N"))
            or (a != "Y" and any(ch.isupper() for ch in a.replace("X", "").replace("^", "")))
            for a in alelos
        )
        if tiene_dominante:
            return trait.fenotipos.get("macho_sano", "Hombre sano")
        return trait.fenotipos.get("macho_afectado", "Hombre afectado")

    tiene_dom = any(
        (a in ("XA", "X^A", "XN", "X^N")) or any(ch.isupper() for ch in a.replace("X", "").replace("^", ""))
        for a in alelos
    )
    tiene_rec = any(
        (a in ("Xa", "X^a")) or any(ch.islower() for ch in a.replace("X", "").replace("^", ""))
        for a in alelos
    )
    if tiene_dom and tiene_rec:
        return trait.fenotipos.get("heterocigota", "Mujer portadora")
    if tiene_dom:
        return trait.fenotipos.get("homocigota_sana", "Mujer sana")
    return trait.fenotipos.get("homocigota_afectada", "Mujer afectada")


def _fenotipo_sexo_influido(g: str, sexo: str, trait: TraitDefinition) -> str:
    alelos = separar_genotipo(g)
    count_c_prima = sum(1 for a in alelos if "'" in a or "’" in a or a == "B")
    es_hombre = _es_sexo_masculino(sexo)

    if es_hombre:
        if count_c_prima >= 1:
            return trait.fenotipos.get("hombre_afectado", "Hombre calvo")
        return trait.fenotipos.get("hombre_sano", "Hombre no calvo")

    if count_c_prima >= 2:
        return trait.fenotipos.get("mujer_afectada", "Mujer calva")
    return trait.fenotipos.get("mujer_sana", "Mujer no calva")


# ---------------------------------------------------------------------------
# Explicaciones didácticas del cruce y progenitores
# ---------------------------------------------------------------------------

def _describir_progenitor(
    etiqueta: str,
    geno: str,
    trait: Optional[TraitDefinition],
    sexo: str,
    factor_ambiental: float,
) -> Dict[str, Any]:
    alelos = separar_genotipo(geno)
    cigo = clasificar_cigocidad(geno)
    feno = fenotipo_desde_genotipo(geno, trait, sexo, factor_ambiental) if trait else geno

    detalle_alelos: List[str] = []
    for a in set(alelos):
        cant = alelos.count(a)
        desc = trait.descripcion_alelos.get(a) if trait else None
        if desc:
            detalle_alelos.append(f"{a} (×{cant}): {desc}")
        else:
            detalle_alelos.append(f"{a} (×{cant})")

    resumen = (
        f"{etiqueta} tiene genotipo {geno} ({cigo}), lo que expresa el fenotipo '{feno}'."
    )
    if detalle_alelos:
        resumen += " Alelos presentes: " + "; ".join(detalle_alelos) + "."

    return {
        "etiqueta": etiqueta,
        "genotipo": geno,
        "alelos": alelos,
        "cigocidad": cigo,
        "fenotipo": feno,
        "detalle_alelos": detalle_alelos,
        "resumen": resumen,
    }


def _construir_explicacion(
    parent1: str,
    parent2: str,
    gametos1: List[str],
    gametos2: List[str],
    trait: Optional[TraitDefinition],
    sexo1: str,
    sexo2: str,
    factor_ambiental: float,
) -> Dict[str, Any]:
    p1_info = _describir_progenitor("Progenitor 1", parent1, trait, sexo1, factor_ambiental)
    p2_info = _describir_progenitor("Progenitor 2", parent2, trait, sexo2, factor_ambiental)

    notas: List[str] = []
    if trait and trait.tipo == "mendeliano":
        notas.append(
            "En dominancia completa, basta un alelo dominante para manifestar el rasgo dominante; "
            "el rasgo recesivo solo se observa cuando ambos alelos son recesivos."
        )
        if p1_info["cigocidad"] == "Heterocigoto" and p2_info["cigocidad"] == "Heterocigoto":
            notas.append(
                "Aunque ambos progenitores muestran el fenotipo dominante, cada uno porta el alelo recesivo "
                "oculto y puede transmitirlo a la descendencia."
            )
    elif trait and trait.tipo == "intermedio":
        notas.append(
            "En herencia intermedia, el heterocigoto presenta un fenotipo intermedio entre ambos homocigotos."
        )
    elif trait and trait.tipo == "codominante":
        notas.append(
            "En codominancia, ambos alelos se expresan de forma simultánea y visible en el heterocigoto."
        )
    elif trait and trait.tipo == "abo":
        notas.append(
            "En el sistema ABO existen tres alelos (IA, IB e i): IA e IB son codominantes entre sí y ambos dominan sobre i."
        )
    elif trait and trait.tipo == "x_ligado":
        notas.append(
            "En herencia ligada al X, las hembras (XX) tienen dos alelos y pueden ser portadoras, "
            "mientras que los machos (XY) tienen un solo alelo en X (hemizigotos)."
        )
    elif trait and trait.tipo == "sexo_influido":
        notas.append(
            "En caracteres influidos por el sexo, la expresión del mismo genotipo depende del sexo del individuo."
        )

    return {
        "progenitor1": p1_info,
        "progenitor2": p2_info,
        "gametos_p1": gametos1,
        "gametos_p2": gametos2,
        "notas": notas,
    }


# ---------------------------------------------------------------------------
# Motor de cruces
# ---------------------------------------------------------------------------

def _cromosomas_sexuales_gametos(sexo: str) -> List[str]:
    if _es_sexo_masculino(sexo):
        return ["X", "Y"]
    return ["X"]


def _sexo_desde_cromosomas(c1: str, c2: str) -> str:
    if c1 == "Y" or c2 == "Y":
        return "XY"
    return "XX"


def cuadro_punnett(
    parent1: str,
    parent2: str,
    trait: Optional[TraitDefinition] = None,
    sexo1: str = "XX",
    sexo2: str = "XY",
    factor_ambiental: float = 1.0,
) -> Dict[str, Any]:
    """Calcula el cuadro de Punnett teórico y las proporciones esperadas."""
    gametos1 = generar_gametos(parent1)
    gametos2 = generar_gametos(parent2)
    usa_sexo = bool(trait and trait.tipo in ("x_ligado", "sexo_influido"))

    if trait and trait.tipo == "x_ligado":
        gametos1, gametos2, sexo1, sexo2 = _ajustar_gametos_x(parent1, parent2, sexo1, sexo2)

    sex_gam1 = _cromosomas_sexuales_gametos(sexo1) if (trait and trait.tipo == "sexo_influido") else [None]
    sex_gam2 = _cromosomas_sexuales_gametos(sexo2) if (trait and trait.tipo == "sexo_influido") else [None]

    matriz = []
    conteo_geno: Counter = Counter()
    conteo_feno: Counter = Counter()
    total = 0

    g1_sorted = sorted(gametos1)
    g2_sorted = sorted(gametos2)

    for g1 in g1_sorted:
        fila = []
        for g2 in g2_sorted:
            hijo = combinar_gametos(g1, g2)
            if trait and trait.tipo == "x_ligado":
                sexo_hijo = _sexo_hijo(g1, g2, trait)
                feno = fenotipo_desde_genotipo(hijo, trait, sexo_hijo, factor_ambiental)
                celda = {"genotipo": hijo, "fenotipo": feno, "sexo": sexo_hijo}
                fila.append(celda)
                conteo_geno[hijo] += 1
                conteo_feno[feno] += 1
                total += 1
            elif trait and trait.tipo == "sexo_influido":
                sub_fenos = []
                for s1 in sex_gam1:
                    for s2 in sex_gam2:
                        sexo_hijo = _sexo_desde_cromosomas(s1 or "X", s2 or "X")
                        feno = fenotipo_desde_genotipo(hijo, trait, sexo_hijo, factor_ambiental)
                        sub_fenos.append((sexo_hijo, feno))
                        conteo_geno[hijo] += 1
                        conteo_feno[feno] += 1
                        total += 1
                resumen_feno = " / ".join(sorted({f for _, f in sub_fenos}))
                fila.append({"genotipo": hijo, "fenotipo": resumen_feno, "sexo": "XX/XY"})
            else:
                sexo_hijo = "XX"
                feno = fenotipo_desde_genotipo(hijo, trait, sexo_hijo, factor_ambiental) if trait else hijo
                celda = {"genotipo": hijo, "fenotipo": feno, "sexo": sexo_hijo}
                fila.append(celda)
                conteo_geno[hijo] += 1
                conteo_feno[feno] += 1
                total += 1
        matriz.append(fila)

    proporciones_geno = {
        k: {
            "count": v,
            "fraccion": f"{v}/{total}",
            "porcentaje": round(100 * v / total, 2),
            "cigocidad": clasificar_cigocidad(k),
        }
        for k, v in conteo_geno.items()
    }
    proporciones_feno = {
        k: {"count": v, "fraccion": f"{v}/{total}", "porcentaje": round(100 * v / total, 2)}
        for k, v in conteo_feno.items()
    }

    explicacion = _construir_explicacion(
        parent1, parent2, g1_sorted, g2_sorted, trait, sexo1, sexo2, factor_ambiental
    )

    return {
        "usa_sexo": usa_sexo,
        "gametos_p1": g1_sorted,
        "gametos_p2": g2_sorted,
        "matriz": matriz,
        "total_celdas": total,
        "genotipos": proporciones_geno,
        "fenotipos": proporciones_feno,
        "ratio_esperado": _ratio_string(proporciones_feno),
        "explicacion": explicacion,
    }


def _ajustar_gametos_x(p1: str, p2: str, s1: str, s2: str) -> Tuple[List[str], List[str], str, str]:
    def gametos_xx(g: str) -> List[str]:
        alelos = separar_genotipo(g)
        if len(alelos) >= 2:
            return sorted(set(alelos[:2]))
        return sorted(set(alelos))

    def gametos_xy(g: str) -> List[str]:
        alelos = separar_genotipo(g)
        x_alelo = next((a for a in alelos if a != "Y"), "X")
        return [x_alelo, "Y"]

    if _es_sexo_masculino(s1):
        return gametos_xy(p1), gametos_xx(p2), s1, s2
    return gametos_xx(p1), gametos_xy(p2), s1, s2


def _sexo_hijo(g1: str, g2: str, trait: Optional[TraitDefinition]) -> str:
    if "Y" in g1 or "Y" in g2:
        return "XY"
    return "XX"


def _ratio_string(proporciones: Dict[str, Dict]) -> str:
    counts = [v["count"] for v in proporciones.values()]
    if not counts:
        return ""
    g = reduce(gcd, counts)
    ratios = [c // g for c in counts]
    return ":".join(str(r) for r in ratios)


def simular_cruce(
    parent1: str,
    parent2: str,
    n: int = 100,
    trait: Optional[TraitDefinition] = None,
    sexo1: str = "XX",
    sexo2: str = "XY",
    factor_ambiental: float = 1.0,
    seed: Optional[int] = None,
) -> Dict[str, Any]:
    """Simulación estocástica de N descendientes."""
    if seed is not None:
        random.seed(seed)

    gametos1 = generar_gametos(parent1)
    gametos2 = generar_gametos(parent2)
    usa_sexo = bool(trait and trait.tipo in ("x_ligado", "sexo_influido"))

    if trait and trait.tipo == "x_ligado":
        gametos1, gametos2, sexo1, sexo2 = _ajustar_gametos_x(parent1, parent2, sexo1, sexo2)

    sex_gam1 = _cromosomas_sexuales_gametos(sexo1) if (trait and trait.tipo == "sexo_influido") else None
    sex_gam2 = _cromosomas_sexuales_gametos(sexo2) if (trait and trait.tipo == "sexo_influido") else None

    conteo_geno: Counter = Counter()
    conteo_feno: Counter = Counter()
    hijos = []

    for _ in range(n):
        g1 = random.choice(gametos1)
        g2 = random.choice(gametos2)
        hijo = combinar_gametos(g1, g2)

        if trait and trait.tipo == "x_ligado":
            sexo_hijo = _sexo_hijo(g1, g2, trait)
        elif trait and trait.tipo == "sexo_influido" and sex_gam1 and sex_gam2:
            sexo_hijo = _sexo_desde_cromosomas(random.choice(sex_gam1), random.choice(sex_gam2))
        else:
            sexo_hijo = "XX"

        feno = fenotipo_desde_genotipo(hijo, trait, sexo_hijo, factor_ambiental) if trait else hijo
        conteo_geno[hijo] += 1
        conteo_feno[feno] += 1
        hijos.append({"genotipo": hijo, "fenotipo": feno, "sexo": sexo_hijo})

    teorico = cuadro_punnett(parent1, parent2, trait, sexo1, sexo2, factor_ambiental)

    comparativa = []
    todos_fenos = set(conteo_feno.keys()) | set(teorico["fenotipos"].keys())
    for f in sorted(todos_fenos):
        obs = conteo_feno.get(f, 0)
        esp_pct = teorico["fenotipos"].get(f, {}).get("porcentaje", 0)
        esp_count = round(esp_pct / 100 * n, 1)
        comparativa.append({
            "fenotipo": f,
            "observado": obs,
            "esperado": esp_count,
            "frecuencia_obs": round(100 * obs / n, 2) if n else 0,
            "frecuencia_esp": esp_pct,
            "desviacion": round(obs - esp_count, 1),
        })

    return {
        "usa_sexo": usa_sexo,
        "n": n,
        "hijos_muestra": hijos[:20],
        "genotipos": {
            k: {
                "count": v,
                "porcentaje": round(100 * v / n, 2),
                "cigocidad": clasificar_cigocidad(k),
            }
            for k, v in conteo_geno.items()
        },
        "fenotipos": {k: {"count": v, "porcentaje": round(100 * v / n, 2)} for k, v in conteo_feno.items()},
        "teorico": teorico,
        "comparativa": comparativa,
        "explicacion": teorico["explicacion"],
    }


# ---------------------------------------------------------------------------
# Definiciones de rasgos predefinidos (los 4 temas)
# ---------------------------------------------------------------------------

TRAITS: Dict[str, TraitDefinition] = {
    "monohibrido_color": TraitDefinition(
        nombre="Color de semilla (Mendel)",
        tipo="mendeliano",
        alelos=["A", "a"],
        fenotipos={
            "AA": "Amarillo",
            "Aa": "Amarillo",
            "aA": "Amarillo",
            "aa": "Verde",
        },
        descripcion_alelos={
            "A": "alelo dominante (semilla amarilla)",
            "a": "alelo recesivo (semilla verde)",
        },
    ),
    "dihibrido": TraitDefinition(
        nombre="Color y forma de semilla (Mendel)",
        tipo="mendeliano",
        alelos=["A", "a", "B", "b"],
        fenotipos={
            "AABB": "Amarillo redondo",
            "AABb": "Amarillo redondo",
            "AaBB": "Amarillo redondo",
            "AaBb": "Amarillo redondo",
            "AAbb": "Amarillo rugoso",
            "Aabb": "Amarillo rugoso",
            "aaBB": "Verde redondo",
            "aaBb": "Verde redondo",
            "aabb": "Verde rugoso",
        },
        descripcion_alelos={
            "A": "dominante (semilla amarilla)",
            "a": "recesivo (semilla verde)",
            "B": "dominante (semilla lisa/redonda)",
            "b": "recesivo (semilla rugosa)",
        },
    ),
    "intermedio_mirabilis": TraitDefinition(
        nombre="Color de flor (Mirabilis jalapa)",
        tipo="intermedio",
        alelos=["R", "r"],
        fenotipos={
            "RR": "Roja",
            "Rr": "Rosada",
            "rR": "Rosada",
            "rr": "Blanca",
            "heterocigoto": "Rosada",
        },
        descripcion_alelos={
            "R": "alelo rojo",
            "r": "alelo blanco (en heterocigoto Rr da rosado)",
        },
    ),
    "codominancia_roano": TraitDefinition(
        nombre="Pelaje roano (vacuno)",
        tipo="codominante",
        alelos=["R", "B"],
        fenotipos={
            "RR": "Rojo",
            "BB": "Blanco",
            "RB": "Roano",
            "BR": "Roano",
            "codominante": "Roano",
        },
        descripcion_alelos={
            "R": "alelo pelaje rojo",
            "B": "alelo pelaje blanco (juntos en RB dan roano)",
        },
    ),
    "abo": TraitDefinition(
        nombre="Sistema sanguíneo ABO",
        tipo="abo",
        alelos=["IA", "IB", "i"],
        fenotipos={},
        descripcion_alelos={
            "IA": "antígeno A (dominante sobre i)",
            "IB": "antígeno B (dominante sobre i)",
            "i": "sin antígeno A/B (recesivo)",
        },
    ),
    "x_ligado_daltonismo": TraitDefinition(
        nombre="Daltonismo (ligado a X)",
        tipo="x_ligado",
        alelos=["A", "a"],
        fenotipos={
            "homocigota_sana": "Mujer sana",
            "heterocigota": "Mujer portadora",
            "homocigota_afectada": "Mujer daltónica",
            "macho_sano": "Hombre sano",
            "macho_afectado": "Hombre daltónico",
        },
        cromosoma="X",
        descripcion_alelos={
            "XA": "cromosoma X con alelo normal",
            "Xa": "cromosoma X con alelo recesivo de daltonismo",
            "Y": "cromosoma Y",
        },
    ),
    "sexo_influido_calvicie": TraitDefinition(
        nombre="Calvicie (influida por el sexo)",
        tipo="sexo_influido",
        alelos=["C'", "C"],
        fenotipos={
            "hombre_afectado": "Hombre calvo",
            "hombre_sano": "Hombre no calvo",
            "mujer_afectada": "Mujer calva",
            "mujer_sana": "Mujer no calva",
        },
        descripcion_alelos={
            "C'": "alelo de calvicie (dominante en hombres, recesivo en mujeres)",
            "C": "alelo sin calvicie",
        },
    ),
}


CASOS_PREDEFINIDOS = [
    {
        "id": "mono_aa_Aa",
        "tema": "1. Genética mendeliana",
        "nombre": "Monohíbrido Aa × Aa (3:1)",
        "trait": "monohibrido_color",
        "parent1": "Aa",
        "parent2": "Aa",
        "sexo1": "XX",
        "sexo2": "XY",
        "descripcion": "Cruce monohíbrido clásico. F2 esperado 3 amarillo : 1 verde.",
    },
    {
        "id": "dihi_AaBb",
        "tema": "1. Genética mendeliana",
        "nombre": "Dihíbrido AaBb × AaBb (9:3:3:1)",
        "trait": "dihibrido",
        "parent1": "AaBb",
        "parent2": "AaBb",
        "sexo1": "XX",
        "sexo2": "XY",
        "descripcion": "Segregación independiente de dos loci. Ratio 9:3:3:1.",
    },
    {
        "id": "intermedio_Rr",
        "tema": "3. Interacciones alélicas",
        "nombre": "Herencia intermedia (Mirabilis) Rr × Rr",
        "trait": "intermedio_mirabilis",
        "parent1": "Rr",
        "parent2": "Rr",
        "sexo1": "XX",
        "sexo2": "XY",
        "descripcion": "Dominancia incompleta. F2 1 roja : 2 rosada : 1 blanca.",
    },
    {
        "id": "codom_RB",
        "tema": "3. Interacciones alélicas",
        "nombre": "Codominancia roano RB × RB",
        "trait": "codominancia_roano",
        "parent1": "RB",
        "parent2": "RB",
        "sexo1": "XX",
        "sexo2": "XY",
        "descripcion": "Ambos alelos se expresan. 1 rojo : 2 roano : 1 blanco.",
    },
    {
        "id": "abo_IAi_IBi",
        "tema": "3. Interacciones alélicas",
        "nombre": "ABO: IAi × IBi",
        "trait": "abo",
        "parent1": "IAi",
        "parent2": "IBi",
        "sexo1": "XX",
        "sexo2": "XY",
        "descripcion": "Alelos múltiples. Posibles grupos A, B, AB y O.",
    },
    {
        "id": "x_portadora_sano",
        "tema": "4. Herencia ligada al sexo",
        "nombre": "Daltonismo: portadora × sano",
        "trait": "x_ligado_daltonismo",
        "parent1": "XAXa",
        "parent2": "XAY",
        "sexo1": "XX",
        "sexo2": "XY",
        "descripcion": "Mujer portadora × hombre sano. 50% hijas portadoras, 50% hijos daltónicos.",
    },
    {
        "id": "calvicie_hetero",
        "tema": "4. Herencia influida por el sexo",
        "nombre": "Calvicie: C'C × C'C",
        "trait": "sexo_influido_calvicie",
        "parent1": "C'C",
        "parent2": "C'C",
        "sexo1": "XX",
        "sexo2": "XY",
        "descripcion": "Alelo dominante en hombres, recesivo en mujeres.",
    },
]


def obtener_trait(trait_id: str) -> Optional[TraitDefinition]:
    return TRAITS.get(trait_id)


def listar_casos() -> List[Dict]:
    return CASOS_PREDEFINIDOS