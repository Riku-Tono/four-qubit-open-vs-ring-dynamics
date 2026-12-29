# Why `|1000>` and `|0100>` have the same `Q03` and state distance

## Conclusion

The equality is enforced by an antiunitary symmetry of the complete weak-link Hamiltonian family, not by an accidental agreement of the time integrals.

Use the fixed site reflection

`r = (0 3)(1 2)`

and its unitary representation `R`. It preserves every Hamiltonian term: the seam edge `(0,3)` and central edge `(1,2)` are fixed, while `(0,1)` and `(2,3)` are exchanged. Therefore `[R,H(lambda)]=0` for every existing lambda.

Because the four-cycle is bipartite with partitions `{0,2}` and `{1,3}`, define

`Gamma = Z0 Z1 Z2 Z3 X0 X2`.

`Z0Z1Z2Z3` changes the sign of every transverse `X_i` term. `X0X2` changes the sign of every `ZZ` edge, including the weighted seam, because each edge joins the two bipartitions. Hence

`Gamma H(lambda) Gamma^-1 = -H(lambda)`.

The product `U=R Gamma` also anticommutes with every `H(lambda)` and maps the initial states as

`U|1000> = -|0100>`.

Finally, the Hamiltonian matrices are real in the computational basis. With complex conjugation `K`, define the antiunitary map

`Theta = U K`.

Although `U` anticommutes with `H`, the complex conjugation reverses the sign of `i`. Consequently

`Theta exp(-i H(lambda)t) = exp(-i H(lambda)t) Theta`.

Thus, up to an irrelevant global minus sign,

`|psi_0100(lambda,t)> = Theta |psi_1000(lambda,t)>`

at the same lambda and time.

## State distance

The saved state distance is determined by

`|<psi(lambda=0,t)|psi(lambda,t)>|`.

An antiunitary map conjugates the inner product but preserves its magnitude. Because the same `Theta` maps both evolutions, the overlap magnitude—and therefore the pointwise state distance—is exactly the same for the two initial states.

The saved pointwise maximum discrepancy is about `1.13e-9`, occurring where the distance is only about `2e-7`; this is conditioning from evaluating `sqrt(2-2|overlap|)` near zero. The time-RMS curves agree to `1.22e-15`.

## Connected correlations and `Q03`

For `Theta^-1 A_i Theta = s_i^A A_r(i)`, the exact signs are:

| channel | site 0 | site 1 | site 2 | site 3 |
|---|---:|---:|---:|---:|
| X | - | - | - | - |
| Y | + | - | + | - |
| Z | + | - | + | - |

Therefore each connected correlation difference obeys

`Delta C_ij^(AA)[0100] = s_i^A s_j^A Delta C_r(i)r(j)^(AA)[1000]`.

Reflection permutes the six pairs as

`01 <-> 23`, `02 <-> 13`, `03 -> 03`, and `12 -> 12`.

Squaring removes every sign. The all-pair denominator is unchanged because it is only permuted, and the seam numerator is unchanged because pair `03` is fixed. Hence `w03(t,lambda)` and its separately integrated version `Q03(lambda)` are symmetry invariants.

Stored-array checks give:

- pointwise all-channel difference-norm residual: `4.21e-15`
- pointwise seam squared-energy residual reconstructed from saved arrays: `1.00e-15`
- integrated `Q03` residual: `4.40e-15`

The larger saved pointwise `w03` residual, `3.34e-7`, occurs at `lambda=0.5, t=0.018`, where the difference norm is only `1.16e-8`, just above the inherited `1e-8` ratio floor. It is ratio amplification of roundoff, not symmetry breaking.

## Why `E_RMS` differs

The end-interior occupation contrast is not invariant under `Theta`. For the `Z` channel,

`Z0 -> +Z3`, `Z1 -> -Z2`, `Z2 -> +Z1`, `Z3 -> -Z0`.

Since `R_i=(1-Z_i)/2`, a minus sign maps an occupation to its complement `1-R`, not merely to a reflected site. Explicitly,

`R0[0100]=R3[1000]`,

`R1[0100]=1-R2[1000]`,

`R2[0100]=R1[1000]`,

`R3[0100]=1-R0[1000]`.

It follows that

`E[0100]=(R3-R0+R2-R1)[1000]/2`,

which is not the original `E[1000]=(R0+R3-R1-R2)/2`. This is why `Q03` and state distance coincide while `E_RMS` generally does not. At `lambda=1`, the saved arrays additionally satisfy `E_0100(t)=-E_1000(t)` to `8.33e-16`, so their RMS values coincide there.

## Boundary

This is an exact finite-system symmetry statement for the specified Hamiltonian, site ordering, two fixed initial states, and the defined observables. It is not evidence for transport, causation, a phase transition, or a general initial-state equivalence.


[August reproduction package](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0%2C2) · [Report index](../../README.md#18-extension-artifacts-audit-status-and-updated-boundary)
