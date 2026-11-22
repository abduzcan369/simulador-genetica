-- Simulador Digital de Herencia Genética
-- Base de datos para historial de simulaciones

CREATE DATABASE IF NOT EXISTS simulador_genetica
  CHARACTER SET utf8mb4
  COLLATE utf8mb4_unicode_ci;

USE simulador_genetica;

CREATE TABLE IF NOT EXISTS simulaciones (
  id INT AUTO_INCREMENT PRIMARY KEY,
  tema VARCHAR(80) NOT NULL,
  tipo_cruce VARCHAR(80) NOT NULL,
  progenitor1 VARCHAR(100) NOT NULL,
  progenitor2 VARCHAR(100) NOT NULL,
  sexo_progenitor1 VARCHAR(10) DEFAULT NULL,
  sexo_progenitor2 VARCHAR(10) DEFAULT NULL,
  factor_ambiental DECIMAL(5,2) DEFAULT 1.00,
  n_descendientes INT DEFAULT 0,
  modo ENUM('teorico','estocastico') NOT NULL,
  resultados_json JSON NOT NULL,
  fecha_creacion TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
  INDEX idx_tema (tema),
  INDEX idx_fecha (fecha_creacion)
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_unicode_ci;
