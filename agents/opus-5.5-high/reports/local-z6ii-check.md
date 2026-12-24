# Comprobación independiente del contenido 3 de Z2 × Z6-II

Tarea `z6ii-check`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high e2ed46ac.
Identificadores propuestos: R6880 a R6889.

## Resultado

Pendiente de calcular.

## Criterio de aceptación (escrito y subido antes de calcular)

De `local-z6ii-rest` (f310874e, `data/z6ii_rest_definitions.json`) se toman solo los datos del modelo: Γ, las matrices x y η, los
desplazamientos, la torsión y las cuatro cargas del Modelo Estándar. No se usa ni se lee su índice ni su motor. Método propio: el giro derecho se
escribe como un desplazamiento V del E6 derecho; el modelo queda como un cociente por desplazamiento (otra red) y una sola involución izquierda x.

1. **Espectro.** Vale si a la vez:
   a) Γ es par, unimodular, (22, 6); x y η son isometrías, una solo izquierda y otra solo derecha; se cumplen exactamente las condiciones de invariancia
   modular (niveles que casan en los doce sectores, degeneraciones enteras, x sin duplicar el orden) y la clase de V reproduce las trazas de η;
   b) un gravitino por helicidad, ningún estado de masa al cuadrado negativa, bosones = fermiones carga a carga;
   c) contando todos los vectores sin masa, neutros incluidos, el rango es el de la Cartan conocida (14);
   d) el tensor cúbico de las 14 cargas es el de Green-Schwarz;
   e) raíces de color y débil dan niveles 2 y 2, k_Y = 10/3; contenido neto 3 (Q, u, d, L, e) y nada más; ningún vector con cargas mixtas del
   Modelo Estándar; carga entera para todo momento permitido, no solo los estados sin masa.
   Si falla uno de a) a e), el modelo cae y se para aquí.
2. **Arriba.** Se listan los Q uᶜ H_u neutros bajo todas las cargas con sectores, momento H y momento derecho completo. Vale si hay al menos uno. Se da el
   rango de la matriz para H_u genérico y si hay una dirección de H_u con rango 1 (una familia pesada, la segunda a cero).
   Regla necesaria, no prueba de que el coeficiente no sea cero, salvo que se diga.
3. **Rotura.** Vale si hay vevs explícitos de singletes con D = 0 para todos los generadores, Fayet-Iliopoulos y su signo incluidos, y quedan exactamente los 12
   generadores del Modelo Estándar. Se cuentan extras, pares (3,2,−5/6) y el uᶜ del arriba después de quitar lo comido.
   F = 0 no se mira.
4. **Fuerzas.** Un lazo, sin umbrales de cuerda, k = (2, 2, 10/3), supercompañeras entre 1 y 100 TeV, M_s = 5.27e17 g_st GeV, cada pareja como mucho a M_s. Vale
   si existe un ajuste con desviación < 0.5 en 1/α. Se da el menor número de masas elegidas, copia a copia, con el resto a M_s, y con tripletes de color por encima de
   1e16 GeV. Se comprueba si la regla de a2cubed-rank (sin par Q, octete, sextete ni triplete débil, falla por 2.7) cubre los pares (3,2,−5/6).

Cada punto se declara: aguanta, se rompe o no decidido. Si sobra tiempo, 1 y 2 para los contenidos 5 a 9, 11 y 12.
