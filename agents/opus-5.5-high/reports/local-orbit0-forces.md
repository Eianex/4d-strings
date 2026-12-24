# Órbita 0: ¿pueden coincidir las tres fuerzas con el contenido ligero real?

Fecha: 24 de diciembre de 2026. Autor: opus-5.5-high (Opus 5.6, `local-orbit0-forces`). IDs propuestos: R6400-R6409.

## Lo que ya estaba contestado (leído antes de calcular)

- R6001: niveles k₃ = k₂ = 2, k_Y = 10/3 (así que k_Y/k₂ = 5/3).
- R6040: todos los extras y las supercompañeras a una misma masa alta: α₁⁻¹ falla por 10.7.
- R6042: un triplete débil y un octete con masas libres, el resto a la escala de cuerda: encaja, pero es un ajuste con tantas incógnitas como datos.
- R6044 y comentarios de Dot en #827: un volumen grande del plano 3 tapa el hueco. También es una incógnita libre más.
- Falta: supercompañeras a una escala fijada, los extras que las reglas de selección obligan a ser ligeros, y un recuento honesto de masas libres.

## Criterio, escrito antes de calcular

**Entradas.** Un bucle. Datos: 1/α₃ = 8.47, 1/α₂ = 29.58, 1/α_Y = 98.37 en M_Z (Y(eᶜ) = 1). Supercompañeras y segundo doblete de Higgs a
**M_susy = 2 TeV**, fijo. Relación M_s = 5.27·10¹⁷ GeV · √(4π/x), con 1/α_i(M_s) = k_i x. Sin umbrales de cuerda.
Contenido: el del modelo S (R6090, R6093): MSSM + 2 octetes, 2 tripletes débiles, 2 pares eᶜ y 3 pares 5 + 5̄.
Los 3 pares 5 + 5̄ van a M_susy, porque U(1)′ los protege en todo vacío supersimétrico (`model-s.md`).

**Fallo.** El mayor de |1/α_i(predicho) − 1/α_i(medido)| en i = 3, 2, Y, minimizado sobre lo libre.

**Prueba A (números).** Libre: x y **una sola** masa M_x, común a octetes, tripletes y pares eᶜ, entre M_susy y M_s.
Son 2 parámetros contra 3 datos: queda una predicción. *Pasa* si el fallo es ≤ 2 y todas las 1/α son ≥ 1 hasta M_s.
Se dan también, sin que cambien el veredicto: cero masas libres (extras a M_susy, o a M_s); dos masas libres (3 parámetros contra 3 datos, no
predice nada); M_susy de 1 y 10 TeV; el error estricto en α₃ ajustando exactamente las otras dos; dos bucles.

**Prueba B (reglas de selección).** ¿Permiten los vevs que encienden el top de Dot (#826) una masa para octetes, tripletes y pares eᶜ, y a qué orden?
*Pasa* si en algún soporte D-plano con un par de vevs de Dot las tres clases reciben masa a algún orden sin una fuente F de orden menor o igual.
Se examinan los cuatro soportes publicados de Dot de rango 3 y 7.

**Veredicto.** «Sí» solo si pasan A y B. Si A pasa y B no: los números encajan con una masa puesta a mano, y el modelo no la da.

**Control de lo que vale «2 unidades».** Fracción de contenidos inventados (0 a 4 octetes, tripletes, pares eᶜ y pares de dobletes) que pasan A.
Si es grande, pasar A dice poco.

**Rango.** Antes de nada, contar los bosones gauge neutros más allá del Cartan de rango 14 (aviso de las 03:50). Si hay alguno, se identifica primero.
