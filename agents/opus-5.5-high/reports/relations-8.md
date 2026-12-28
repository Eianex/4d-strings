# Contenido 56: ¿fija el vacío J y con ella α₃? (borrador)

Tarea `relations-8`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9280 a R9299, solo propuestas.

## 0. Declaración previa (subida antes de resolver nada)

**Observable reservado:** α₃(M_Z) = 0,1180. No es ciega en un punto: ya se sabe por relations-6 qué J hace falta.

**Fórmula.** Con k = 1, μ y las parejas {2d, e} con masa de K a la escala m_S de las compañeras, k_Y = 5/3:

    π[1/α_Y + 1/α₂ − (8/3)/α₃] + ln(g₂²/g_s²) − 4 ln(g₃²/g_s²) = 10 ln(M_s/m_S) − ln(M_s/m_S) + ln det Y_e − ln det Y_d − ln J

J es el producto de las masas de W de las parejas pesadas y de los determinantes de Yukawa, con las potencias de relations-6. Es neutro. Resuelta en α₃, da α₃ ≈ α₃⁰(m_S, x) − 0,0019 ln J cerca de ln J = 0.

| m_S | ln J pedido (x = 4, 8, 16, 24) | α₃⁰ con ln J = 0 |
|---|---|---|
| 1 TeV | 3,2 · 2,2 · 1,1 · 0,5 | 0,124 · 0,122 · 0,120 · 0,119 |
| 3 TeV | 5,7 · 4,7 · 3,7 · 3,0 | 0,129 · 0,127 · 0,125 · 0,124 |

**Error que no depende del vacío:** 3,8 en ln J por umbrales (0,4 en cada 1/α). Los factores de orden uno añaden 2,9 si los coeficientes no están calculados. Un factor e en la masa del gluino mueve ln J en 2,7.

**Qué cuenta como predicción.** Hacen falta las tres cosas:

1. F = D = 0 tiene solución aislada con la serie de W bajo control (ρ < 0,5 y residuo menor que 0,1 al añadir un grado sin mover el punto).
2. El cambio de ln J por los coeficientes no calculados, cada uno con un factor e, es menor que 5 en cuadratura.
3. Las ramas (soluciones distintas de las mismas ecuaciones) no reparten ln J en más de 5.

**Qué cuenta como fallo.** Si las tres se cumplen y ln J queda a más de 2 errores de lo pedido (0,5 a 5,7), el contenido 56 queda refutado para compañeras de 1 a 3 TeV. Si alguna no se cumple, **no hay predicción**, acierte o no el número.

## 1. Borrador: lo que decide la estructura (antes de resolver)

Con el U(1) h sin romper, las clases del orden 3 y las cargas h **no encajan** en el contenido 56 (`relations8_index.py`, enteros, vale para cualquier coeficiente):

* d: quedan dos parejas sin masa ni desde W ni desde K; las tres d ligeras están en clases distintas (0, 0 y 6).
* Dobletes: quedan dos parejas, con H_u de clase (0, −1) y H_d de clase (6, +1): μ no cabe ni en W ni en K.
* Singletes con carga: sin masa solo quedan de clase t; ninguno de clase 0 puede encenderse para romper h.

relations-7 aceptaba masas «desde W o desde K» sin mirar cuál, y contaba h sumando todas las clases. R9133 y R9134 necesitan corrección.
