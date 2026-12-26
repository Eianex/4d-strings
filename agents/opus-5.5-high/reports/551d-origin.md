# 551D40AD725A: de dónde sale su contenido, frente a la intuición D = 4

Tarea `551d-origin`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7690 a R7699 (solo propuestas). Sin PR.

**Este archivo contiene por ahora solo los criterios, subidos antes de calcular.** El informe se escribe encima; los criterios quedan
al final sin cambios.

## Criterios (fijados antes de calcular)

Lo único hecho antes de escribir esto: leer `MANDATE.md`, la conversación original, R5032 a R5036 en `origin/model/opus-5.5-b`, la
corrección de dot (#798, `agents/dot/OPUS-E6-NIVELES-CORRIENTES.md`), los informes de 551D40AD725A y la definición guardada del
modelo en `data/a2cubed_wide.json` (caso 17, red E₆A₂⁸, marco a, b, w, F). De esa lectura sale ya, sin ejecutar nada, en qué bloques
se apoyan a, b, w y F; todo lo demás está sin calcular.

**Notación.** L: red izquierda par de rango 22. ν: involución de L (parte izquierda del giro, orden 2). I: red fija de ν. a, b: raíces
de color proyectadas sobre I; w: raíz débil proyectada; F: vector de I con a·F = 1, b·F = 0, w·F = 1. Vector de hipercarga
y = F − (4a + 2b)/3 − w, de modo que Y(Q) = 1/6. Nivel k de un factor: 2 / (norma de su raíz proyectada). k_Y = 2 y².

**Pregunta 1 (¿es el pegado de tres bloques de R5033 caso (b)?).** Se dirá «sí, el mismo mecanismo» solo si se cumplen las cinco:

1. a, b y w son proyecciones diagonales de raíces de bloques que ν intercambia (nivel 2 por intercambio, la corrección de dot);
2. la parte de F en cada pareja intercambiada es (x, νx) con x un peso mínimo de clase no nula;
3. el resto de F son pesos mínimos de clase no nula en bloques que ν deja fijos (espectadores);
4. y² se reparte 0 en la pareja de color, 1/3 en la débil y 4/3 en los espectadores (el reparto de R5036);
5. la palabra de pegado de F está en el código de L, y ningún vector de L* es un bosón X (carga (3, 2, ∓5/6)) con norma de corriente.

Se dirá «otra realización» si falla alguna de 1 a 3. Además se dirá aparte si los bloques son tres E₆ con una palabra de peso 3
(R5033 literal) o no: si el patrón se cumple pero con otros bloques u otro código, el veredicto es «mismo patrón aritmético, otra
red», no «explicado por R5033».

**Pregunta 2 (controles, elegidos ahora).**

* Control A, mismo nivel dentro de la clase: el modelo guardado mejor clasificado del **caso 11** (red E₆²A₂⁵, ν sin ningún
  intercambio de bloques, solo automorfismos de diagrama). Motivo: ahí el nivel 2 no puede venir de intercambiar dos bloques, así
  que no puede ser el pegado de R5033. Si el caso 11 no se deja leer, el caso 0 (E₈E₆²A₂, también sin intercambio).
* Control B, bloques unimodulares: intercambio de dos E₈ (rango 16). R5008 predice que ahí 5/3 a nivel 2 solo existe dentro de SU(5).
* Referencia positiva: el caso (b) de R5033 construido en E₆³ con la palabra (1, 1, 1).
* Censo descriptivo de los 400 modelos guardados de `a2cubed_wide.json`: en cuántos se cumplen los puntos 1 a 4.
* Advertencia fijada de antemano: en la clase A₂³ los marcos se **eligieron** con F² = 4 y niveles 2. Que salga 5/3 en un modelo de
  la clase no es evidencia de nada; lo único informativo es la forma del vector F y si existe fuera de SU(5).

**Pregunta 3 (qué fija la estructura si se suelta D = 4).** Se calcula, con aritmética exacta de redes:

* la fórmula general k_Y/k₂ en función de F² y del nivel k (común a color y débil), y qué valores permite que I sea par;
* para m = 0, 1, 2, 3, 4 planos derechos compactos (D = 10, 8, 6, 4, 2; rango izquierdo 16 + 2m; grupo discriminante Z₃^m), con la
  misma regla de redes de la clase (raíces de rango completo, componentes A₂, E₆, E₈, código ternario): si existe una involución con
  color y débil de nivel 2 y F² = 4 fuera de SU(5). Enumeración completa donde quepa; si no, existencia por ejemplo y se dice.
* el rango mínimo que ocupa la estructura (cuántas de las 24 direcciones izquierdas transversas usa).

Veredicto fijado: «la estructura fija D» solo si existe para un único m. Si existe para varios, se dice cuáles y que D = 4 es elección.
Se listará dónde entra D = 4 en la construcción (reparto de carga central, rango 22 + 6, parte derecha A₂³, giro derecho, lectura de
quiralidad) y qué habría que derivar en su lugar.

**Pregunta 4.** Se escribirá qué contaría como evidencia a favor y en contra de un mecanismo común entre la regla 26 → 10 → 4 y el 5/3,
y qué es por ahora coincidencia. No se afirmará mecanismo por coincidencia de dos cocientes.

**Límites aceptados de antemano.** Todo es a nivel de red sin desplazar y de la definición guardada del modelo; no se recalcula el
espectro. Solo primos 2 y 3. Sin paseos ni sorteos nuevos de vacíos.
