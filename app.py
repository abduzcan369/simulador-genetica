"""
Aplicación Flask del Simulador Digital de Herencia Genética.
"""

from __future__ import annotations
from flask import Flask, render_template, request, jsonify
import genetica_engine as ge

app = Flask(__name__)


@app.route("/")
def index():
    return render_template("index.html")


@app.route("/api/casos")
def api_casos():
    return jsonify(ge.listar_casos())


@app.route("/api/traits")
def api_traits():
    data = {
        k: {
            "nombre": t.nombre,
            "tipo": t.tipo,
            "alelos": t.alelos,
            "cromosoma": t.cromosoma,
        }
        for k, t in ge.TRAITS.items()
    }
    return jsonify(data)


@app.route("/api/cruzar", methods=["POST"])
def api_cruzar():
    data = request.get_json(force=True) or {}
    parent1 = data.get("parent1", "Aa")
    parent2 = data.get("parent2", "Aa")
    trait_id = data.get("trait", "monohibrido_color")
    sexo1 = data.get("sexo1", "XX")
    sexo2 = data.get("sexo2", "XY")
    factor = float(data.get("factor_ambiental", 1.0))
    modo = data.get("modo", "teorico")  # teorico | estocastico
    n = int(data.get("n", 100))
    seed = data.get("seed")
    trait = ge.obtener_trait(trait_id)

    if modo == "estocastico":
        resultado = ge.simular_cruce(
            parent1, parent2, n=n, trait=trait,
            sexo1=sexo1, sexo2=sexo2,
            factor_ambiental=factor, seed=seed,
        )
    else:
        resultado = ge.cuadro_punnett(
            parent1, parent2, trait=trait,
            sexo1=sexo1, sexo2=sexo2,
            factor_ambiental=factor,
        )

    return jsonify({
        "ok": True,
        "modo": modo,
        "resultado": resultado,
    })


@app.route("/api/status")
def api_status():
    return jsonify({
        "ok": True,
        "traits": list(ge.TRAITS.keys()),
        "casos": len(ge.CASOS_PREDEFINIDOS),
    })


if __name__ == "__main__":
    app.run(debug=True, host="0.0.0.0", port=5000)
