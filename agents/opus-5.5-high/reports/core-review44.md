> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17037 (heurístico), un solo registro puesto al integrar. *Sin comparar con las pruebas escritas.*

**BORRADOR, parado por orden del 31 de diciembre. Llega hasta el paso 1: derivación propia de los Lemas 3, 4 y 5 y de la regla blanda, leyendo solo los enunciados de core-final @ a84e41ce. No he leído las pruebas del autor, así que no hay comparación. No he encontrado ningún error real.**

- Eslabón de la ley: Lemas 3, 4 y 5; de ellos cuelgan el 24 y el 12 (Lema 7) y el Lema 10.
- Impuesto: la lista de core-final, con los Lemas 1 y 2.
- Deducido: los mismos enunciados, a mano, con un camino distinto en el Lema 5. Los signos del Lema 5, por programa exacto en D = 4 y 5.
- Qué justifica seguir o cerrar: los enunciados salen por segunda vez. La comparación con la prueba escrita (pasos 2 a 4 del encargo) queda sin hacer.

Mismo modelo que el autor; un solo autor; sin revisar. Estado: `heuristic` (a mano), y `symbolic` para los signos (`scripts/core_review44.py`).

## Por pasos

1. **Lema 3.** El giro w = p∧q/M² lleva p a p + q y es nilpotente. En bases empujadas, el vértice es una función covariante sobre los q nulos, que forman una sola órbita. Lo que no cambia bajo los giros que dejan fijo q tiene peso ≥ 0 bajo q → tq: sale un polinomio en t. El peso 0 obliga a la representación trivial: G no ve el espín. La polarización debe contener un trivial de SO(D − 3): solo tensores simétricos, con (e·p)ʲ. El peso 1 da q·W y q∧e·Σ.
2. **Regla blanda.** Los otros polos quedan lejos de q = 0, porque las masas son discretas. El resto se prolonga a q = 0 (Hartogs; en D = 4, en cada rama). Cambiar e → e + λq da (1) a orden q⁰. A orden q da (2) más un término simétrico en e y q; al intercambiar e y q, cada parte se anula sola.
3. **Lema 4.** Los operadores que mueven osciladores cambian el espín, y el término constante no lo ve. Por eso todo campo que acompañe a ∂X·e ∂̄X·e tiene solo modo cero: es de peso (0, 0) y es un número (Lema 2). Una derivada total por debajo de ε⁰ volvería al orden siguiente con el signo del modo, sgn(n), que ningún campo local da.
4. **Lema 5, camino distinto.** Dos cuerdas pesadas x, y cambian un gravitón: residuo en Q² = 0, y después Q → 0.
   - *Paso previo:* ningún vértice lleva una cuerda de nuestro mundo a otra que el gravitón no atrae, por (1).
   - *Espín j ≥ 3:* sea J el mayor. Existe, porque hay finitas cuerdas sin masa (fila 4). La regla (1), para absorber y para emitir, da G_b G_a = 0 y G_b† G_a = 0; luego G = 0.
   - *Primer orden en Q, con traza sobre y:* S = −T′ cumple i[S_φ, S_θ] = S_[φ,θ] para todos los giros y empujes. Es una representación de Lorentz de dimensión finita.
   - *La adjunta:* (2) para un gravitón emitido, con (R), dice que U_θ = (S_θ̄)† también se conserva. La misma identidad da i[S_φ, U_θ] = U_[φ,θ]. Con su adjunta, U = S. Una representación finita y unitaria de Lorentz es trivial: **T′ = 0 y Σ = J.**
   - *D = 4 con una sola mano:* S_φ es nilpotente y conmuta con su adjunto; luego es cero.

**Lo que este camino ahorra, si resiste una lectura:** no usa el cruce de un gravitón (el paso 2 del Lema 5, señalado como el más débil) ni el Lema 10. Sí usa (R): sin ella queda T′ = −S con S una representación no unitaria de Lorentz.

## Control exacto

Con T′ = c·S y S un índice vectorial de Lorentz, la identidad a primer orden admite c = 0 y c = −1, y excluye c = 1, 1/2 y −2, en D = 4 y en D = 5. El caso c = −1 no es hermítico en los empujes: lo quita (R). El programa comprueba los signos en un solo juego de momentos y una sola representación; no es una prueba general.

## Sin hacer

- Leer las pruebas de L3, la regla blanda, L4 y L5, y compararlas.
- El cruce del autor (paso 2), su inversa del residuo y su orden de límites (paso 4).
- Si L3 a L5 leen algo fuera de la fila 2.
- El comentario en #857.
