# Desplazamientos extra de orden 2 en las redes de rango 12 y 10, y el marco E3A

Tarea `rank12-order2`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: model/opus-5.5-high 3d21d9d5.

## Criterio de aceptación (escrito y subido antes de calcular)

**Pregunta.** ¿Hay exactamente tres familias completas, con N = 1, fuera de SU(5), sin taquiones y sin color neto de más?

**Lectura.** Color A₂ y débil A₁ de nivel 2, F en la red invariante con F² = 4, F·(a, b, w) = (1, 0, 1) y F·h entero: k = (2, 2, 10/3) y cargas
enteras. «Fuera de SU(5)» es que las raíces dentro del espacio de a, b, w, F son solo las 8 de color y débil.

1. **Conjunto.** (a) Las once redes de `quotient_three_rank12.TYPES`, con cada desplazamiento δ de orden 2 que conmuta con θ, y después todos los h de
   orden 6 y nivel ajustado. (b) El marco E3A con un desplazamiento de orden 3 que mueve puntos fijos; si da redes nuevas de rango 12 o 10,
   lo mismo que en (a). Se dirá qué parte es completa y qué parte es muestra, con números.
2. **Filtro de R6443** (solo k_P impar puede dar tres). Pide Z6-I, N = 1 y det 768 en rango 14. Antes de usarlo se mira si aquí se cumplen
   las hipótesis. Si no se cumplen, no se usa: se cuenta todo y se dice si la regularidad se ve o no.
3. **Validación antes de creer una cuenta.** La cuenta de vectores y el motor modular exacto tienen que coincidir, carga a carga y sector a sector,
   en al menos un h de cada clase de red (det, raíces) que cambie las multiplicidades, y en cinco modelos o más en total. Diferencia admitida: cero.
4. **Acierto.** Tres Q, u, d, L, e netos, ningún otro neto con carga del Modelo Estándar, fuera de SU(5), confirmado por el motor exacto. Entonces:
   espectro completo, Green–Schwarz, bosones de gauge neutros, y fuerzas a un bucle con el contenido real. Nada más.
5. **Final negativo.** El conjunto exacto de 1, y qué números de familias salen.

Memoria: un proceso, 200 MB como mucho.

**Ampliación (24 de diciembre, tras reanudar; escrita y subida antes de calcularla).** `index-audit` ha visto que en det 192 un negativo cayó porque color y débil
solo se buscaban en raíces de nivel 2. También valen como diagonal de dos factores de nivel 1 (toda inmersión de índice 2 de SU(3) o SU(2) en un grupo de
nivel 1 es así). El punto 1 tiene ese mismo hueco. Se añade:

6. *Rango verdadero*: ningún bosón de gauge neutro bajo el Cartan de rango dim I.
7. *Lecturas diagonales*: todos los h de las redes de rango 12 y 10, con color, débil o los dos como diagonal, una por órbita de Weyl. Cada mitad conmuta con
   la hipercarga; F ∈ I, F² = 4, F·h entero.
8. *Redes de rango 18 que salen con δ*: ahí solo cabe la diagonal. Los h no caben en una lista: si se cuentan, será una muestra y se dirá su tamaño.
9. *Acierto*: tres familias netas exactas, ningún exótico neto, un campo sin masa neutro bajo el Modelo Estándar que une las mitades, motor exacto igual a la
   cuenta y D = 0 (todas las D, con el término de Fayet–Iliopoulos) con solo 12 generadores sin romper. F = 0 no se mira.

## Estado parcial (EN PAUSA, 24 de diciembre, 12:55). Aún no hay respuesta sobre las tres familias

* **El filtro de R6443 no se aplica**: pide rango 14 y det 768, y estas redes tienen rango 12 o 10. La cuenta es barata, así que se contará todo sin filtro.
  No hace falta muestra de control aparte; el programa anota k_P para ver si la regularidad se repite.
* **Los desplazamientos de orden 2 son todos gauge** (*symbolic*). D₁ vale 3 o 1 en las once redes; H = N/(1 − θ)Γ tiene orden D₁² impar y H[2] = 0. Todo δ de
  orden 2 que conmuta con θ está en I/2: 4095 candidatos no nulos en rango 12 y 1023 en rango 10. De nivel ajustado, 1791 y 255 por red.
* **Lista de redes** (*numerical*, completa para un δ, módulo el grupo de Weyl): 94 casos en las seis redes de rango 12 y 53 en las cinco de rango 10. En unos
  pocos la red nueva gana raíces que θ mueve; el toro común completo tiene entonces rango 18 y θ es de orden 3 a la izquierda. Ahí las cargas de
  los bosones tienen norma 2 o 2/3 (niveles 1 y 3), nunca 1: no hay color ni débil de nivel 2. *El argumento está hecho; el programa lo comprobará caso a caso en `one`.*
* **Validación** (*numerical*): motor exacto y cuenta, diferencia cero en los cuatro sectores, en 21 redes distintas de rango 12, un h al azar en cada una. Todas N = 1 y sin
  taquiones. Pico de memoria, 158 MB. **Se detuvo antes de acabar**: faltan las demás redes de rango 12 (al menos las de 60 y 54 raíces) y todas las de rango 10.

**Siguiente paso exacto:** `rank12_order2.py one` (todas las redes y todos los h, ligero); después `check E4A 1`, las que faltan de `check E4B 1`, y `e3a`.
