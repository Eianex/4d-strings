# Pruebas baratas sobre los modelos de tres familias en det 192

Tarea `det192-tests`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6700 a R6709. Todavía sin resultados: esto es el criterio, subido antes de calcular.

## Criterio de aceptación (escrito y subido antes de calcular)

**Entrada.** 26:1055, 26:1059 y 25:203 con sus vevs (`local-det192-check` 6b4c56fa). Después, los demás aciertos de `index-audit` a niveles (2, 2, 10/3)
con cargas enteras y escalares que atan las mitades (271 filas en su lista a las 13:27, sin publicar). No se repite el recorrido.
De los que no son esos tres solo se sabe lo que dice el índice de `index-audit`; se dirá.

**Reglas de selección.** Suma cero de las 22 cargas, sectores, momento H. Además el momento derecho: el giro derecho se reescribe como
traslación de E6, así que cada campo lleva un P_R y a orden cúbico ΣP_R = 0. Control: a orden cúbico los monomios permitidos deben formar invariantes
del grupo entero de nivel 1. Si uno no puede, falta una regla y se dice.

1. **Matriz up cúbica.** Dos preguntas, con los quarks ligeros sacados de la descomposición del grupo de nivel 1 en el diagonal:
   a. *Existe*: hay una dirección H_u en la que la matriz (todas las Q) x (todas las u) tiene rango 1. Es la prueba de `a2cubed`, comparable con el contenido 28.
   b. *En el vacío*: con las masas cúbicas y los vevs D-planos, sobre las tres Q y tres u ligeras y las direcciones H_u que siguen sin masa: hay una
      con y2/y1 < 0.05 y y1 > 0.3 g. **Pasa** si a y b. **Falla** si toda dirección da y2/y1 > 0.3 (como A8). Entre medias: «hay que ajustar», con el número
      de condiciones. Una dirección que existe solo porque hay muchos H_u se cuenta como ajuste, no como éxito.
2. **Masas de los pares.** Se quitan primero las direcciones que se comen los generadores rotos. Rango numérico, con coeficientes al azar que respetan todo el grupo
   de nivel 1, a orden 3, luego 4 y 5 si hace falta. **Pasa** si a orden 5 o menos solo queda ligero lo que quede en L (el Higgs). Se da el orden de cada tipo y el
   cociente entre la masa menor y la mayor. Rango permitido no es lo mismo que masa grande: se dicen los dos.
3. **Fuerzas a un lazo.** Contenido de después de la rotura. Los generadores rotos entran a su masa M_V, con (3, 2, Y) de cada multiplete vectorial masivo; se da el
   resultado con M_V = M_s, M_s/10 y con el espectro de M_V del vacío. **Cada copia tiene su propia masa.** Datos: tres fuerzas menos 1/α_st = 2. Se da el menor número de copias que hay que bajar
   de M_s para fallar menos de 0.5 en 1/α, con supercompañeras a una masa común de 1 a 10 TeV, pares con color de carga ordinaria por encima de 1e16 GeV y el resto por encima de 1 TeV. Una fuerza
   «sale» solo si hay menos masas ajustadas que datos. Aparte: el fallo con las masas que salen en el punto 2 con coeficientes al azar.
4. **Grupos ocultos.** Factores (y subgrupos regulares) que conmutan con las dos mitades y con Y. b = 3 C2 - ΣT. Se pide b > 0 con la materia que no puede
   ganar masa sin romper el factor, y un punto D-plano con campos neutros bajo él. Con toda la materia sin masa y con la mínima.

**Orden final:** primero el punto 1, luego el 2, luego el número de masas ajustadas, luego el 4; a igualdad, menos pares extra. El contenido 28 de `a2cubed` se pone en la misma tabla con
lo publicado. Nada de F = 0, tamaños de acoplos ni protón.