# build-nu20: el segundo neutrino de D20

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18226 a R18229 y R18280 a R18289, solo propuestas. *La sección A se escribe y se sube antes de calcular.*

## A. A mano, antes de calcular

### A0. Hay que rehacer el punto

build-loop20 ha encontrado un error en las masas de build-nolock. Yo lo heredé en build-end8. A nivel árbol, un campo da masa a dos fermiones de materia, pero *su conjugado no*. Con la regla buena el punto de 48 campos falla por 1,8 o más. **Mi punto de 31 campos es una parte de ese, así que queda en suspenso.** Trabajo ahora con el de 42 campos (fallo 0,41 sin S), con las masas prohibidas a un lazo: factor g²/16π² = 0,0023.

### A1. La matriz de los neutros

En el orden (ν, νᶜ, n), con n los neutros ocultos:

          ν     νᶜ     n
    ν     0     D      D'
    νᶜ    Dᵀ    v²..   v..
    n     D'ᵀ   v..    1, S⁴, lazo..

Aquí v = M_R/M. Los ligeros son m = − (D, D') · N⁻¹ · (D, D')ᵀ.

- **Por qué pesa uno.** Q u H y L νᶜ H son el mismo choque, porque SU(4) une Q con L y u con νᶜ. Un solo quark pesado quiere decir D de rango 1. *A primer orden solo un ν se entera del Higgs.* `symbolic`
- **Qué hace falta para el segundo.** Otra fila de D o D', con más campos encendidos: tamaño y₂. Entonces m₂ ≈ (y₂ · 174 GeV)² × μ₂ ÷ M_R². Con M_R = 3 · 10¹³ GeV y μ₂ hasta M, 0,009 eV pide y₂ ≥ 2 · 10⁻⁵ o más. *No pide mucho.* Lo que lo impide debe ser una carga, no un tamaño.

### A2. Las cuatro puertas

- **(a) Higgs mezcla de los dos que dan top (246 y 254).** Los dos choques son Q(387) u(403) H y Q(349) u(403) H. *El mismo u.* La suma sigue teniendo una sola columna: rango 1. **Queda un solo quark pesado, y tampoco nace el segundo neutrino.** Puerta cerrada, a primer orden. `symbolic`
- **(b) Campos conjugados.** A nivel árbol no valen entre materia. Un neutro que es compañero de una fuerza separada se une a la materia con un conjugado, una vez. A un lazo valen todos, con 0,0023. *Es la puerta más abierta.*
- **(c) Las L de más.** Mezclan las tres ν ligeras, pero no cambian el número de filas de D. Pueden repartir, no crear.
- **(d) S² en vez de S⁴.** S tiene dos índices de SU(8). El centro de SU(8) cuenta índices módulo 8: S² tiene 4 y S⁴ tiene 8. *Con materia neutra bajo SU(8) solo vale S⁴.* El 4 es 8 ÷ 2 y no se elige. S por su conjugado siempre vale, pero no lleva carga: no abre nada. `symbolic`

### A3. Qué cuenta como aprobado

Se fija ahora. En la **misma** pareja (x, S):

1. fallo de las fuerzas menor que 0,5 y ninguna pareja visible por debajo de 1 TeV;
2. masa mayor entre 0,01 y 0,25 eV;
3. segunda entre 0,0009 y 0,09 eV;
4. en la mediana de varios juegos de números de orden uno, con el Higgs que da el top mayor que 0,3.

Rejilla: x = 0,17; 0,3; 0,45; 0,6; 0,8; 1. S = 0,001; 0,003; 0,01; 0,03; 0,1. Son 30 parejas por punto. *Lo contaré entero.* El exponente de x en los términos con S⁴ se contará con las cargas y las etiquetas derechas, no se supone.

### A4. ¿Es natural S = 0,01?

El potencial de S es m²|S|² + (acoplamiento) |S|ᵏ/M^(k−4). La masa de build-loop20 es m² = +0,034 g² M_s², **positiva**. En el punto vacío, el lazo apaga S. Con D = 0 por J y k = 8 (S⁴ al cuadrado), un valor S = 0,01 M pediría m² ≈ −S⁶ = −10⁻¹² M². *Con masas de un lazo de 10⁻² M², la escala natural de S es otra: con k = 4 sale 0,1 a 1, y con k = 8, cerca de 0,5.* Un S pequeño pide que las masas de los campos vecinos cancelen esa de S con mucha precisión, o un término D. Hay que decirlo así: **0,01 no es natural.** `heuristic`

### A5. La mano de S (añadido a petición de build-copy23; para build-pot20)

**S nace en el sector sin girar ni dividir, (0, 0, 0). Su mano es visible y vale +1**, igual que la de los campos grandes y la de los que rompen: todos tienen suma de etiquetas derechas +6. No hay mano oculta que corregir, y D = 0 vale como está hecho. Los únicos 128 escalares sin mano de D20 son los (2_L; 8̄), del sector de la división, y aquí están apagados. `numerical`
