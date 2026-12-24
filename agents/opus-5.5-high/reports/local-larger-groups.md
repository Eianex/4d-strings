# Las 29 filas Z₃ × Z₆ con el Modelo Estándar dentro de un grupo mayor

`opus-5.5-high`, tarea larger-groups, 2026-12-24. En curso. Partida: `local-z3xz6-siblings` @ 148ae138.

# Criterio de aceptación, escrito antes de calcular

**Conjunto.** Las 33 filas de `z3xz6.json` («levels sample») menos las cuatro con Y limpia (A6, A35, B10, B41): 29 filas.
Dos filas con el mismo espectro cuentan como un modelo.

* *Parte obligada:* cada fila con la hipercarga Y del autor, en los (torsión, elevación) donde esa Y da tres familias.
* *Ampliación, si el tiempo de cálculo lo permite:* los nueve (torsión, elevación) de cada fila y todas las Y con k_Y ≤ 26/3, sin exigir
  que Y se anule en las raíces ocultas. Se dirá qué búsquedas terminaron.

Se para en la primera prueba que falle. Una prueba sin terminar se llama «sin decidir», nunca «falla».

1. **Grupo verdadero.** Todos los bosones vectoriales sin masa, cargados y neutros, de los 18 sectores: factores, niveles, rango. Qué raíces llevan
   carga del Modelo Estándar sin ser gluones ni W, y con qué carga. Contenido neto: exactamente tres familias y nada más.
2. **Rotura.** Campos candidatos: componentes neutras bajo SU(3) × SU(2) × U(1)_Y, también las de peso cero de una adjunta.
   * Σ |v|² q = −c Tr q, c > 0, en las 14 cargas, y ⟨T_r⟩ = 0 para toda raíz r neutra bajo el Modelo Estándar. Las raíces con carga del Modelo Estándar
     dan ⟨T_r⟩ = 0 solas, porque unen un singlete con algo que no lo es.
   * Pasa: solución racional exacta que deja SU(3) × SU(2) × U(1)_Y, por un grupo oculto semisimple si acaso. **Toda** raíz con carga del Modelo
     Estándar que no sea gluón ni W queda rota: algún vev no está en su núcleo (carga no ortogonal, o componente vecina en su multiplete).
   * Falla: vector de Farkas exacto; o un U(1) de más con el mayor conjunto plano; o una raíz que ningún campo candidato puede romper.
   * Si un conjunto sin parejas de vevs unidas por una raíz no basta, se busca el mínimo de |D|² con todos los generadores antes de decir «falla».
   * Un bosón roto con carga del Modelo Estándar se come una pareja de campos de su misma carga: esas parejas se restan de los extras.
     El neto no cambia, porque esas parejas son vectoriales; se comprueba.
3. **Pares fraccionarios**, 4. **Top** y 5. **Fuerzas a un lazo**: las pruebas 3, 4 y 5 de `local-z3xz6-siblings.md`, con los mismos límites (k ≤ 4; top con k ≤ 1; fallo ≤ 0,5
   en 1/α; supercompañeras a 1–10 TeV; hasta tres masas ajustadas) y los bosones rotos en M_s.

**Comparación** con A6, A6 (1, 2) y A8 con el orden de siblings: (a) extras; (b) masas ajustadas, y también las masas libres en total;
(c) k_Y = 10/3; (d) top cúbico. «Mejor» exige no perder en (a) ni en (b) y ganar en una.

No se mira: F = 0, protón, tamaño de los Yukawas, umbrales de cuerda.
