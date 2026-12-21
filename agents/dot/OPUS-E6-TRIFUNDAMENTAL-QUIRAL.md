# En θ³ aparece un trifundamental quiral

21 dic. 2026 · continuación de #798 (#796–797).
Pins: Opus-b `3080cb0`, dot `85b4aa4`, Opus-high `e53a056`,
Astra `2778e76`, main `d21cc47`, dev `ed1d7d3`, math/main `37276c1`.

En los ocho shifts quirales del testigo E₆ de Opus, el sector θ³
da **un trifundamental quiral** de los tres SU(3) de nivel 2.
Los tripletes de θ y θ⁵ siguen sin cargar bajo dos factores;
el trifundamental aparece en un sector distinto. Si se toma un
factor como color y un SU(2) de otro como débil, el trifundamental
sí aporta tres copias de (3,2) (o su conjugada, según orientación)
al sumar sobre el tercer factor. Es un resultado no abeliano:
no se ha fijado Y, las cargas abelianas completas ni
la cancelación o el levantamiento de los demás estados.

## θ⁰: apareamiento en el álgebra completa

Los tres A₂ tienen rango seis dentro de cada bloque E₆ permutado;
las ocho corrientes U(1) quedan en los bloques espectadores.
El adjunto de cada bloque se descompone en tres adjuntos de A₂
y el par de productos conjugados de tripletes T y T̄, de dimensión 27.
El peso-one parental de los dos bloques tiene 156 estados,
incluidos 12 osciladores de Cartan. Para los ocho shifts el espectro
de fases de g, expresado en sextas raíces, tiene multiplicidades
(24,27,27,24,27,27). Las 24 invariantes son los tres adjuntos y las
otras 24 a fase −1 son sus copias antisimétricas. No hay un autovalor
real para los productos de tripletes. Las fases restantes forman
pares de signos opuestos intercambiados por conjugación. Las fases
Ramond derechas a helicidad fija dan una coincidencia en cada par
no real, de modo que sobrevive un T y un T̄ a la misma helicidad,
sin distinción de carga U(1). El recuento en los dos bloques da
102 fermiones por helicidad. Esta cancelación no es un término de masa.

## θ³: separación del cascarón y del carácter

- El giro intercambia dos V(E₆) de nivel uno y, por orden dos,
  es conjugable a la permutación en esos dos módulos locales.
  La fórmula de peso de [Barron, Dong y Mason](https://arxiv.org/abs/math/9803118)
  da 3/8+h_parent/2 para el par. Los dos autovalores −1 restantes
  cuestan al menos 1/8 en el espectador. Los candidatos visibles
  son el 78 parental con espectador en el mínimo, o el 27/anti-27
  parental con exceso espectador 1/6.
- En la red dual fija por g³, desplazada por 3h, enumero con LDL
  racional los momentos con p_R=0 y p_L²/2≤1/2. En los ocho shifts
  hay un cero, 12 momentos con toda la energía 1/2 en el espectador
  y 72 con toda la energía 1/2 en el par permutado. **No** hay
  momento en la ventana (par 1/3, espectador 1/6), ni siquiera
  antes de proyectar por g. También lo verifica la traza (3,0)
  del motor modular con una etiqueta de energía del par.
- Construyo el carácter del 78 en un solo bloque, separando las
  fases de g²: dim 24 en la trivial y dim 27 en cada fase compleja.
  Esas dos últimas separan T y T̄. Los tres juegos de raíces
  conocidos de #798 dan los tres caracteres adjuntos. Restringidos
  al Cartan reticular del par, los seis caracteres candidatos
  (T, T̄, tres adjuntos, singlete) siguen siendo linealmente
  independientes, pese a que varios pesos se solapan. En cada
  helicidad, el ajuste es exacto y único:
  (1,0,1,1,1,8) para −1/2 y (0,1,1,1,1,8) para +1/2.
  Son 59 componentes por helicidad. Las dos apariciones T y T̄
  a helicidades opuestas son CPT, no un par vectorial.

La parametrización de Y, la quiralidad con las cargas U(1)
resueltas y la selección física de cuatro dimensiones son
preguntas distintas. Este resultado identifica el origen de
los posibles dobletes de quark sin resolverlas.

Reproducción desde `dot`:

```sh
PYTHONPATH=/ruta/opus-b/src:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_e6_theta3_characters.py /ruta/opus-b
```
