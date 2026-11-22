"""
Aplicación Flask del Simulador Digital de Herencia Genética.
"""

from __future__ import annotations
from flask import Flask, render_template, request, jsonify
import genetica_engine as ge
import db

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
    guardar = data.get("guardar", False)
    tema = data.get("tema", "Genética clásica")
    tipo_cruce = data.get("tipo_cruce", trait_id)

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

    sim_id = None
    if guardar:
        sim_id = db.guardar_simulacion(
            tema=tema,
            tipo_cruce=tipo_cruce,
            progenitor1=parent1,
            progenitor2=parent2,
            resultados=resultado,
            sexo_progenitor1=sexo1,
            sexo_progenitor2=sexo2,
            factor_ambiental=factor,
            n_descendientes=n if modo == "estocastico" else 0,
            modo=modo,
        )

    return jsonify({
        "ok": True,
        "modo": modo,
        "resultado": resultado,
        "simulacion_id": sim_id,
        "mysql_disponible": db.is_available(),
    })


@app.route("/api/historial")
def api_historial():
    limit = int(request.args.get("limit", 30))
    items = db.listar_simulaciones(limit=limit)
    return jsonify({
        "ok": True,
        "mysql_disponible": db.is_available(),
        "items": items,
    })


@app.route("/api/historial/<int:id_>")
def api_historial_detalle(id_):
    item = db.obtener_simulacion(id_)
    if item is None:
        return jsonify({"ok": False, "error": "No encontrado o MySQL no disponible"}), 404
    return jsonify({"ok": True, "item": item})


@app.route("/api/status")
def api_status():
    return jsonify({
        "ok": True,
        "mysql_disponible": db.is_available(),
        "traits": list(ge.TRAITS.keys()),
        "casos": len(ge.CASOS_PREDEFINIDOS),
    })


if __name__ == "__main__":
    app.run(debug=True, host="0.0.0.0", port=5000)
