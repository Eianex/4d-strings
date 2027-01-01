# build-stopfall: ¿qué frena la caída de los neutros?

*Entrega en curso. La parte A está escrita a mano y subida antes de contar.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18715 a R18724, solo propuestas. Un autor, sin lector.

## Fórmula de B, lista para usar (build-vac34)

Campos encendidos φ_a con pesos x_a = |φ_a|² ÷ φ², Σ x = 1, y D = F = 0. Cada estado gana M² = κ g² φ². Con t = g² φ² ÷ M_s²:

    V(φ) − V(0) = μ_ex g² M_s² φ² − (M_s⁴ ÷ 32π⁴) Σᵢ ± nᵢ [ J(π κᵢ t) − J(0) + π κᵢ t · π/3 ]

+ bosones, − fermiones; nᵢ, grados de libertad reales; μ_ex, la masa² media exacta en el origen en g² M_s². A orden φ⁴:

    V₄ = (g⁴ φ⁴ ÷ 64π²) Σᵢ ± nᵢ κᵢ² · ln(κᵢ t ÷ 0,84).

Las κ:

- **fermiones que quedan:** una pareja cuyas cargas suman las de φ_a (o las opuestas) recibe masa g|φ_a|. κ son los autovalores de A·A, con A la matriz de esas entradas √x_a. Dos grados por autovalor.
- **bosones ordinarios:** la misma cuenta con los *fermiones que faltan*: uno por escalar ordinario, uno por raíz que queda y uno por cada dirección de Cartan (entrada g p_a φ_a). Dos grados por autovalor.
- **impares:** κ = Σ_a K_a x_a, con el K de siempre. Dos grados por escalar complejo.

Control: STr κ ÷ 2, en unidades 1/48π², tiene que dar la masa² media de la regla. Programa: `build_stopfall.py line N34 CAMPOS`, o `vac N34 CAMPOS` con la numeración de build-vac24.

## A. A mano, antes de calcular

Un campo encendido de tamaño φ da a otros estados masa Mᵢ² = κᵢ g² φ². El número κᵢ sale de los productos de árbol. g es el acoplo y M_s² = 1/α′.

**A1. Lo que aporta cada estado.** La cuerda corta la integral en M_s: el tiempo propio τ₂ solo recorre la región fundamental F. Cada grado de libertad bosónico da

    v(M) = − (M_s⁴ ÷ 32π⁴) J(x),   x = π M² ÷ M_s²,   J(x) = ∫_F d²τ τ₂⁻³ e^(−x τ₂).

Un fermión da lo mismo con el signo cambiado. Desarrollando en x:

- orden φ²: + M² M_s² ÷ 96π². Es la regla de contar que ya usábamos (U = 1/48π² por escalar complejo). `symbolic`
- orden φ⁴: (M⁴ ÷ 64π²) · ln(M² ÷ 0,84 M_s²). Ahí está la c del encargo, para los estados ligeros: no es libre, la fija F. `symbolic`

**A2. El signo de B, al revés de lo que parece.** Por debajo de M_s el logaritmo es *negativo*. Por tanto un bosón baja la energía a orden φ⁴ y un fermión la sube. *Para frenar por debajo de M_s hace falta B < 0: exceso de fermiones en M⁴.* Un B > 0 solo frenaría por encima de M_s, donde la fórmula no vale.

**A3. Pero el orden φ⁴ engaña.** J decrece siempre y es convexa. Entonces, sumando todos los órdenes de los estados ligeros:

- cada fermión que gana masa empuja hacia fuera, *siempre*;
- cada bosón que gana masa empuja hacia dentro, *siempre*;
- el empujón es h(x) = ∫_F d²τ τ₂⁻² e^(−x τ₂), y se apaga cuando la masa del estado llega a M_s ÷ √π.

La fuerza a lo largo de la dirección es

    dV/dφ² = (g² M_s² ÷ 32π³) Σᵢ ± κᵢ h(π κᵢ g² φ² ÷ M_s²),   + bosones, − fermiones.

Si los fermiones que ganan masa no tienen bosones detrás, no hay freno nunca. **El freno es un relevo: los estados con κ grande se apagan antes; los de κ pequeño quedan mandando.**

- El origen cae si Σ ± κ < 0: ganan los fermiones.
- La caída se para si *los estados más ligeros de los que ganan masa son bosones*. En φ⁴ eso se ve como STr κ² < 0 con STr κ < 0: fermiones pocos y pesados contra bosones muchos y ligeros.

`symbolic`, suponiendo solo los estados sin masa del origen.

**A4. El tamaño.** El apagado ocurre en π κ g² φ² ≈ M_s². Con κ ≈ 1/2 y g² = 0,39 (1/α = 32) sale φ² ≈ 1,6 M_s². *Salvo casi cancelación de Σ ± κ en el origen, el freno de un lazo está en φ² de orden M_s² ÷ g², no en 0,03 ni en 0,13.* Con casi cancelación, a primer orden:

    φ²(freno) ≈ |STr κ| M_s² ÷ [ 3 g² |STr κ²| · (ln(0,84 ÷ κ g² φ²) − ½) ].

**A5. Qué cancela la ley de los gemelos.** La operación t se escribe t = (−1)^F · u, y u conmuta con la supercarga de la madre t². Cada supermultiplete de la madre tiene u = ±1. Con u = +1 sobreviven sus bosones; con u = −1, sus fermiones. Los campos encendidos tienen u = +1, así que las masas de árbol no mezclan los dos grupos. Entonces, para cualquier función f de la masa,

    STr_pares f(M²) = Σ_multipletes u · n · f(M²).

Los múltiplos de la fuerza de la madre que siguen enteros (los gemelos) tienen todos la misma masa. Cada uno entra con su *traza de u*:

| múltiplo de SU(5), con u = (+,+,+,−,−) | traza de u |
|---|---:|
| 5 | 3 − 2 = +1 |
| 10 | 3 + 1 − 6 = −2 |
| 24 | (+1)² − 1 = 0 |

*Esta es la regla de suma sin dirección:* B es una suma de caracteres de u. Los múltiplos con mitad y mitad no cuentan, a ningún orden. Lo que queda son singletes, múltiplos con traza y los cajones impares. `symbolic`

**A6. Los cajones impares.** No tienen madre. Sus escalares ganan κ = Σ K φ²/φ² total, con cualquier signo. Si κ < 0, empujan hacia fuera y acaban encendiéndose. Sus fermiones, si los hay, cuentan como fermiones.

**A7. ¿Es el orden completo?** Falta:

- los estados pesados de la cuerda: cambian m² en el origen (lo mide la diferencia entre masa exacta y regla) y añaden un φ⁴ sin logaritmo;
- las correcciones de árbol a M² de orden g⁴φ⁴ ÷ M_s². Entran igual que c. *Por eso c no se puede despreciar cuando κ g² φ² llega a M_s²*;
- que D y F se ajustan. El ajuste es δφ² ≈ |μ| M_s² y solo suma una constante cuando φ² es mayor;
- dos lazos: g² N ÷ 16π².

**A8. Un control exacto.** Hay direcciones que son módulos exactos: campos del cajón 0 *en un solo plano* con suma de cargas cero. En el plano 3 el giro es 4/12, así que solo los sectores con potencias de t³ notan φ. Ahí V(φ) se puede escribir entero, con todos los estados pesados: es un tercio del de la cuerda t³, con la red inclinada entre un plano izquierdo y el plano 3. Lo usaré para medir el error de A3.

**A9. Apuestas.** (a) En la 70, los fermiones mandan y no hay freno por debajo de φ² = 0,3 M_s². (b) Las cuentas de N24 y 15:2 salen del mismo signo. (c) Los impares de la 70 tienen K de los dos signos, y los negativos cambian de signo antes de cualquier freno.
