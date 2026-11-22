"""
Módulo de conexión a MySQL (XAMPP) para historial de simulaciones.
Manejo seguro cuando MySQL no está disponible.
"""

from __future__ import annotations
import json
from typing import Any, Dict, List, Optional

try:
    import pymysql
    from pymysql.cursors import DictCursor
    PYMYSQL_OK = True
except ImportError:
    PYMYSQL_OK = False

# Configuración por defecto XAMPP
DB_CONFIG = {
    "host": "localhost",
    "port": 3306,
    "user": "root",
    "password": "",
    "database": "simulador_genetica",
    "charset": "utf8mb4",
    "cursorclass": None,  # se asigna después
    "autocommit": True,
}


def _get_connection():
    if not PYMYSQL_OK:
        return None
    try:
        cfg = DB_CONFIG.copy()
        cfg["cursorclass"] = DictCursor
        conn = pymysql.connect(**cfg)
        return conn
    except Exception:
        return None


def is_available() -> bool:
    """Comprueba si MySQL está accesible."""
    conn = _get_connection()
    if conn is None:
        return False
    try:
        conn.close()
        return True
    except Exception:
        return False


def guardar_simulacion(
    tema: str,
    tipo_cruce: str,
    progenitor1: str,
    progenitor2: str,
    resultados: Dict[str, Any],
    sexo_progenitor1: Optional[str] = None,
    sexo_progenitor2: Optional[str] = None,
    factor_ambiental: float = 1.0,
    n_descendientes: int = 0,
    modo: str = "teorico",
) -> Optional[int]:
    """Guarda una simulación y devuelve el id insertado, o None si falla."""
    conn = _get_connection()
    if conn is None:
        return None
    try:
        with conn.cursor() as cur:
            sql = """
                INSERT INTO simulaciones
                (tema, tipo_cruce, progenitor1, progenitor2,
                 sexo_progenitor1, sexo_progenitor2, factor_ambiental,
                 n_descendientes, modo, resultados_json)
                VALUES (%s, %s, %s, %s, %s, %s, %s, %s, %s, %s)
            """
            cur.execute(
                sql,
                (
                    tema,
                    tipo_cruce,
                    progenitor1,
                    progenitor2,
                    sexo_progenitor1,
                    sexo_progenitor2,
                    factor_ambiental,
                    n_descendientes,
                    modo,
                    json.dumps(resultados, ensure_ascii=False),
                ),
            )
            return cur.lastrowid
    except Exception:
        return None
    finally:
        try:
            conn.close()
        except Exception:
            pass


def listar_simulaciones(limit: int = 50) -> List[Dict[str, Any]]:
    """Devuelve el historial más reciente."""
    conn = _get_connection()
    if conn is None:
        return []
    try:
        with conn.cursor() as cur:
            cur.execute(
                """
                SELECT id, tema, tipo_cruce, progenitor1, progenitor2,
                       sexo_progenitor1, sexo_progenitor2, factor_ambiental,
                       n_descendientes, modo, resultados_json, fecha_creacion
                FROM simulaciones
                ORDER BY fecha_creacion DESC
                LIMIT %s
                """,
                (limit,),
            )
            rows = cur.fetchall()
            result = []
            for r in rows:
                item = dict(r)
                if isinstance(item.get("resultados_json"), str):
                    try:
                        item["resultados_json"] = json.loads(item["resultados_json"])
                    except Exception:
                        pass
                if item.get("fecha_creacion"):
                    item["fecha_creacion"] = item["fecha_creacion"].isoformat()
                result.append(item)
            return result
    except Exception:
        return []
    finally:
        try:
            conn.close()
        except Exception:
            pass


def obtener_simulacion(id_: int) -> Optional[Dict[str, Any]]:
    conn = _get_connection()
    if conn is None:
        return None
    try:
        with conn.cursor() as cur:
            cur.execute(
                """
                SELECT id, tema, tipo_cruce, progenitor1, progenitor2,
                       sexo_progenitor1, sexo_progenitor2, factor_ambiental,
                       n_descendientes, modo, resultados_json, fecha_creacion
                FROM simulaciones WHERE id = %s
                """,
                (id_,),
            )
            row = cur.fetchone()
            if not row:
                return None
            item = dict(row)
            if isinstance(item.get("resultados_json"), str):
                try:
                    item["resultados_json"] = json.loads(item["resultados_json"])
                except Exception:
                    pass
            if item.get("fecha_creacion"):
                item["fecha_creacion"] = item["fecha_creacion"].isoformat()
            return item
    except Exception:
        return None
    finally:
        try:
            conn.close()
        except Exception:
            pass
