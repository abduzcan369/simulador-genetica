/* Simulador Digital de Herencia Genética – frontend */

const $ = (sel) => document.querySelector(sel);
const $$ = (sel) => document.querySelectorAll(sel);

let casos = [];
let traits = {};

// ---------------------------------------------------------------------------
// Init
// ---------------------------------------------------------------------------
async function init() {
  await Promise.all([cargarStatus(), cargarCasos(), cargarTraits()]);
  bindEvents();
  toggleNField();
  actualizarVisibilidadSexoPorTrait();
}

async function cargarStatus() {
  try {
    const r = await fetch("/api/status");
    const d = await r.json();
    const bar = $("#status-bar");
    if (d.mysql_disponible) {
      bar.textContent = "MySQL conectado · Historial disponible";
      bar.className = "status-bar ok";
    } else {
      bar.textContent = "MySQL no disponible · El historial no se guardará";
      bar.className = "status-bar fail";
    }
  } catch {
    $("#status-bar").textContent = "Error de conexión con el servidor";
    $("#status-bar").className = "status-bar fail";
  }
}

async function cargarCasos() {
  const r = await fetch("/api/casos");
  casos = await r.json();
  const grid = $("#casos-grid");
  grid.innerHTML = "";
  casos.forEach((c) => {
    const btn = document.createElement("button");
    btn.className = "caso-btn";
    btn.innerHTML = `
      <div class="tema">${esc(c.tema)}</div>
      <div class="nombre">${esc(c.nombre)}</div>
      <div class="desc">${esc(c.descripcion)}</div>
    `;
    btn.addEventListener("click", () => aplicarCaso(c));
    grid.appendChild(btn);
  });
}

async function cargarTraits() {
  const r = await fetch("/api/traits");
  traits = await r.json();
  const sel = $("#trait");
  sel.innerHTML = "";
  Object.entries(traits).forEach(([id, t]) => {
    const opt = document.createElement("option");
    opt.value = id;
    opt.textContent = t.nombre;
    sel.appendChild(opt);
  });
  actualizarVisibilidadSexoPorTrait();
}

function actualizarVisibilidadSexoPorTrait() {
  const traitId = $("#trait").value;
  const t = traits[traitId];
  const usaSexo = Boolean(t && (t.tipo === "x_ligado" || t.tipo === "sexo_influido"));
  const camposSexo = $("#campos-sexo");
  if (camposSexo) {
    camposSexo.style.display = usaSexo ? "contents" : "none";
  }
}

function aplicarCaso(c) {
  $("#trait").value = c.trait;
  $("#parent1").value = c.parent1;
  $("#parent2").value = c.parent2;
  $("#sexo1").value = c.sexo1 || "XX";
  $("#sexo2").value = c.sexo2 || "XY";
  actualizarVisibilidadSexoPorTrait();
  $("#modo").value = "teorico";
  toggleNField();
  ejecutarCruce();
}

// ---------------------------------------------------------------------------
// Eventos
// ---------------------------------------------------------------------------
function bindEvents() {
  $("#btn-cruzar").addEventListener("click", ejecutarCruce);
  $("#btn-limpiar").addEventListener("click", limpiarResultados);
  $("#btn-historial").addEventListener("click", cargarHistorial);
  $("#modo").addEventListener("change", toggleNField);
  $("#trait").addEventListener("change", actualizarVisibilidadSexoPorTrait);

  $$(".tab").forEach((tab) => {
    tab.addEventListener("click", () => {
      $$(".tab").forEach((t) => t.classList.remove("active"));
      $$(".tab-content").forEach((c) => c.classList.remove("active"));
      tab.classList.add("active");
      $(`#tab-${tab.dataset.tab}`).classList.add("active");
    });
  });
}

function toggleNField() {
  const est = $("#modo").value === "estocastico";
  $("#n-field").style.display = est ? "block" : "none";
}

// ---------------------------------------------------------------------------
// Ejecutar cruce
// ---------------------------------------------------------------------------
async function ejecutarCruce() {
  const payload = {
    parent1: $("#parent1").value.trim(),
    parent2: $("#parent2").value.trim(),
    trait: $("#trait").value,
    sexo1: $("#sexo1").value,
    sexo2: $("#sexo2").value,
    factor_ambiental: parseFloat($("#factor").value) || 1.0,
    modo: $("#modo").value,
    n: parseInt($("#n").value, 10) || 200,
    guardar: $("#guardar").checked,
    tema: traits[$("#trait").value]?.nombre || "Genética",
    tipo_cruce: $("#trait").value,
  };

  $("#btn-cruzar").disabled = true;
  $("#btn-cruzar").textContent = "Calculando…";

  try {
    const r = await fetch("/api/cruzar", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const d = await r.json();
    if (!d.ok) throw new Error("Error en el servidor");
    mostrarResultados(d);
  } catch (e) {
    alert("Error al ejecutar el cruce: " + e.message);
  } finally {
    $("#btn-cruzar").disabled = false;
    $("#btn-cruzar").textContent = "Ejecutar cruce";
  }
}

function mostrarResultados(d) {
  const section = $("#resultados-section");
  section.hidden = false;

  const res = d.resultado;
  const esEstocastico = d.modo === "estocastico";
  const punnettData = esEstocastico ? res.teorico : res;

  const camposSexo = $("#campos-sexo");
  if (camposSexo) {
    camposSexo.style.display = punnettData.usa_sexo ? "contents" : "none";
  }

  const ratio = esEstocastico
    ? res.teorico?.ratio_esperado || "—"
    : res.ratio_esperado || "—";
  $("#ratio-badge").textContent = `Ratio esperado: ${ratio}`;

  renderPunnett(punnettData);
  renderExplicacion(punnettData.explicacion, punnettData.usa_sexo);

  if (esEstocastico) {
    renderTablaGenotipos("#tabla-geno", res.genotipos);
    renderTabla("#tabla-feno", res.fenotipos, "Fenotipo");
    renderComparativa(res.comparativa || []);
  } else {
    renderTablaGenotipos("#tabla-geno", res.genotipos);
    renderTabla("#tabla-feno", res.fenotipos, "Fenotipo");
    $("#tabla-comparativa").innerHTML =
      '<p class="hint">Cambia a modo estocástico para ver la comparativa teórico vs simulado.</p>';
  }

  section.scrollIntoView({ behavior: "smooth", block: "start" });
}

function renderExplicacion(exp, usaSexo) {
  const box = $("#panel-explicacion");
  if (!box) return;
  if (!exp) {
    box.innerHTML = "<p class='hint'>Sin explicación disponible.</p>";
    return;
  }

  const p1 = exp.progenitor1;
  const p2 = exp.progenitor2;
  const notasHtml = (exp.notas || [])
    .map((n) => `<p class="explicacion-nota">• ${esc(n)}</p>`)
    .join("");

  box.innerHTML = `
    <h3>Explicación del cruce</h3>
    <div class="explicacion-item">
      <strong>${esc(p1.etiqueta)}:</strong> ${esc(p1.resumen)}
    </div>
    <div class="explicacion-item">
      <strong>${esc(p2.etiqueta)}:</strong> ${esc(p2.resumen)}
    </div>
    <div class="explicacion-item">
      <strong>Gametos posibles:</strong>
      P1: <code>${esc((exp.gametos_p1 || []).join(", "))}</code> ·
      P2: <code>${esc((exp.gametos_p2 || []).join(", "))}</code>
      ${!usaSexo ? " · <em>Rasgo no ligado al sexo</em>" : ""}
    </div>
    ${notasHtml}
  `;
}

function renderPunnett(data) {
  if (!data || !data.matriz) {
    $("#punnett-container").innerHTML = "<p class='hint'>Sin datos de Punnett.</p>";
    return;
  }
  const g1 = data.gametos_p1 || [];
  const g2 = data.gametos_p2 || [];
  const matriz = data.matriz;
  const mostrarSexoCelda = Boolean(data.usa_sexo);

  let html = '<table class="punnett-table"><thead><tr><th></th>';
  g2.forEach((g) => {
    html += `<th>${esc(g)}</th>`;
  });
  html += "</tr></thead><tbody>";

  matriz.forEach((fila, i) => {
    html += `<tr><th>${esc(g1[i] || "")}</th>`;
    fila.forEach((celda) => {
      const etiquetaSexo = mostrarSexoCelda && celda.sexo && celda.sexo !== "XX"
        ? " · " + esc(celda.sexo)
        : "";
      html += `<td>
        <div class="geno">${esc(celda.genotipo)}</div>
        <div class="feno">${esc(celda.fenotipo)}${etiquetaSexo}</div>
      </td>`;
    });
    html += "</tr>";
  });
  html += "</tbody></table>";
  $("#punnett-container").innerHTML = html;
}

function renderTablaGenotipos(sel, obj) {
  if (!obj || Object.keys(obj).length === 0) {
    $(sel).innerHTML = "<p class='hint'>Sin datos.</p>";
    return;
  }
  let html = `<table class="data-table"><thead><tr>
    <th>Genotipo</th><th>Cigocidad</th><th>Cantidad</th><th>Fracción / %</th>
  </tr></thead><tbody>`;
  Object.entries(obj).forEach(([k, v]) => {
    const cigo = v.cigocidad || "—";
    const pct = v.porcentaje != null ? v.porcentaje + "%" : (v.fraccion || "");
    const count = v.count != null ? v.count : "";
    html += `<tr>
      <td>${esc(k)}</td>
      <td>${esc(cigo)}</td>
      <td>${count}</td>
      <td>${pct}</td>
    </tr>`;
  });
  html += "</tbody></table>";
  $(sel).innerHTML = html;
}

function renderTabla(sel, obj, label) {
  if (!obj || Object.keys(obj).length === 0) {
    $(sel).innerHTML = "<p class='hint'>Sin datos.</p>";
    return;
  }
  let html = `<table class="data-table"><thead><tr>
    <th>${label}</th><th>Cantidad</th><th>Fracción / %</th>
  </tr></thead><tbody>`;
  Object.entries(obj).forEach(([k, v]) => {
    const pct = v.porcentaje != null ? v.porcentaje + "%" : (v.fraccion || "");
    const count = v.count != null ? v.count : "";
    html += `<tr><td>${esc(k)}</td><td>${count}</td><td>${pct}</td></tr>`;
  });
  html += "</tbody></table>";
  $(sel).innerHTML = html;
}

function renderComparativa(rows) {
  if (!rows.length) {
    $("#tabla-comparativa").innerHTML = "<p class='hint'>Sin datos de comparativa.</p>";
    return;
  }
  let html = `<table class="data-table"><thead><tr>
    <th>Fenotipo</th><th>Observado</th><th>Esperado</th>
    <th>Freq. obs %</th><th>Freq. esp %</th><th>Desviación</th>
  </tr></thead><tbody>`;
  rows.forEach((r) => {
    html += `<tr>
      <td>${esc(r.fenotipo)}</td>
      <td>${r.observado}</td>
      <td>${r.esperado}</td>
      <td>${r.frecuencia_obs}</td>
      <td>${r.frecuencia_esp}</td>
      <td>${r.desviacion}</td>
    </tr>`;
  });
  html += "</tbody></table>";
  $("#tabla-comparativa").innerHTML = html;
}

function limpiarResultados() {
  $("#resultados-section").hidden = true;
  $("#punnett-container").innerHTML = "";
  $("#panel-explicacion").innerHTML = "";
  $("#tabla-geno").innerHTML = "";
  $("#tabla-feno").innerHTML = "";
  $("#tabla-comparativa").innerHTML = "";
}

// ---------------------------------------------------------------------------
// Historial
// ---------------------------------------------------------------------------
async function cargarHistorial() {
  const cont = $("#historial-container");
  cont.innerHTML = "<p class='hint'>Cargando…</p>";
  try {
    const r = await fetch("/api/historial?limit=30");
    const d = await r.json();
    if (!d.mysql_disponible) {
      cont.innerHTML = "<p class='hint'>MySQL no está disponible. No hay historial.</p>";
      return;
    }
    if (!d.items || !d.items.length) {
      cont.innerHTML = "<p class='hint'>No hay simulaciones guardadas todavía.</p>";
      return;
    }
    cont.innerHTML = "";
    d.items.forEach((item) => {
      const div = document.createElement("div");
      div.className = "hist-item";
      div.innerHTML = `
        <strong>#${item.id}</strong> · ${esc(item.tema)} · ${esc(item.tipo_cruce)}
        <br>${esc(item.progenitor1)} × ${esc(item.progenitor2)}
        <span class="meta">
          ${item.modo} · N=${item.n_descendientes} · factor=${item.factor_ambiental}
          · ${item.fecha_creacion || ""}
        </span>
      `;
      cont.appendChild(div);
    });
  } catch {
    cont.innerHTML = "<p class='hint'>Error al cargar el historial.</p>";
  }
}

function esc(s) {
  if (s == null) return "";
  return String(s)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

// Start
init();