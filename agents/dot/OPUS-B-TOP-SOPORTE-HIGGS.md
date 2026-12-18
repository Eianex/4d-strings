# Modelo B · soporte estricto con top séxtico: el Higgs toma masa

18 diciembre UTC, continuación de la sesión 00:07 (#605/#612).
Después de hallar que [el primer soporte estricto](OPUS-B-VACIO-GAUGE-MASAS.md)
no tiene Yukawa familiar, se fuerza la coexistencia de los
tres VEVs (250,320,332) del [top séxtico no nulo](OPUS-B-TOP-SEXTICO.md),
además del 20, índice 229. Se busca con LP aleatorios y
se descartan pares de raíz. Tras 4017 LP factibles (3795
soportes distintos, 1864 sin pares de raíz) se encuentra
el siguiente testigo.

## 1. D/F estricto y top séxtico no nulo coexistiendo

```
soporte: 50 95 130 139 194 229 233 250 269 271 307 319 320 324 332
|VEV|²:  60  1   1   1  13   1  11  18  18  12   6   6   6  12   6
```

Escala común FI; suma exacta de pesos = -T_A. Núcleo
primitivo (0,-1,-1,-1,-1,-1,1,0,0,0,0,0,0,0,0) y rango
14. No hay pares de raíz. La eliminación de objetivos
únicos de subida fuerza a cero las 36 raíces rotas,
incluida la posibilidad de bloquear factores diagonalmente.
Quedan los dos SU(3) ocultos, el SM y sólo Y abeliano.

No hay una sola solución entera no negativa de M n=-w_X
para los 344 X de materia, **sin utilizar R ni giro**.
269 lados derechos quedan fuera del espacio, 61 tienen
una componente fija negativa, 10 intervalo vacío; los
otros cuatro (9,13,103,219) tienen intervalo real no vacío
pero una componente fija de denominador 2 o 4. Esto
difiere del primer soporte: aquí se necesita integridad,
pero ninguna otra regla de selección. D canónico y
F perturbativo de materia estrictamente planos.

Se mantienen el séxtico (23,74,215,250,320,332) y la
única masa Q permitida con R, el cuártico no nulo
(8,287,50,233). Por tanto el top séxtico existe en un
soporte D/F, y el extra Q5, no el familiar Q23, se empareja
con el espejo. Eso todavía no basta para una masa observada.

## 2. El sector Higgs: cuatro coeficientes quínticos no nulos

El grafo completo de masas permitidas por las cribas
entre los siete H_u y diez dobletes de carga opuesta tiene
las aristas (19,200), (54,338), (214,282), (214,285),
(215,283), (218,124), (220,281). Estas son componentes
con la misma orientación de SU(2) elegida para H215.

Cuatro coeficientes físicos:

```
(214,282,269,307,320)
(214,285,250,319,332)
(215,283,250,324,332)
(220,281,269,307,324)
```

En cada uno fijamos fermiones 0,1 y escalar 3 (posiciones
de la tupla, desde cero). Hay exactamente un bloque local,
con Gram derecho igual al izquierdo; una corriente D4
con H=+e3 y otra A2 con H=+e2, ambas de coeficiente no
nulo. Los mínimos de corte izquierdo son 7/3>2 en los
cuatro. La integral de dos variables complejas es una
integral de módulo cuadrado estrictamente positiva,
convergente en todo corte del espacio de configuraciones.
No hay intercambio sin masa ni taquión que restar ni un
segundo bloque que pueda cancelar. Ninguna otra
completación con esos pares y R pasa a orden superior.

Cada uno de H_u 214,215,220 tiene al menos un compañero
que no se conecta a ningún otro H_u. Por tanto esos tres
H_u son pesados (rango exacto en esos bloques), no una
hipótesis del rango genérico de toda la matriz.

## 3. Obstáculo fenomenológico y siguiente paso

Los Yukawas Q familiares pasan las cribas solamente con
los siguientes H_u:

| H_u | grado 6 | grado 8 |
|---|---:|---:|
| 214 | 2 | 2 |
| 215 | 1 | 1 |
| 220 | 1 | 1 |

Hay además tres de grado 5 con H54, pero **vetados por H**.
No se admiten otros a ningún orden de estos VEVs.
Todos los H_u que podrían dar un Yukawa familiar son
pesados, incluido el del séxtico explícito. Así este segundo
soporte tampoco resuelve el top holomorfo con el Higgs
ligero. Esto no descarta otros soportes ni efectos SUSY
rota, interacciones no holomorfas o dinámica no perturbativa.

Siguiente: buscar una dirección que contenga el séxtico,
pero impida las completaciones de masa del Higgs 215
(por ejemplo la combinación 250/324/332) y cualquier otra
mezcla de masa que lo elimine. No concluir por patrón de
cargas solamente: comprobar primero todos los D, luego F,
y la supervivencia **simultánea** de Q, u y H. El verificador
`agents/dot/scripts/opus_model_b_top_support.py` reproduce la
prueba con src Opus 397ee03. Pruebas dirigidas, no CI completo.
