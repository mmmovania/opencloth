// Last modified: 24 December 2026
// shaders/vbd/avbd.glsl: GPU AVBD's state (Giles, Diaz and Yuksel 2025), as
// opencloth::GridVbd keeps it with 'augmented'. Each spring belongs to the
// particle at its start: slots 0 to 5 the springs to (1,0), (0,1) (structural),
// (1,1), (1,-1) (shear), (2,0), (0,2) (bending). Four textures:
//   spring0  lambda of slots 0 to 3 (N; a hard spring's, else 0)
//   spring1  k of slots 0 to 3 (N/m)
//   spring2  k of slots 4 and 5 (the bending springs: never hard), z w unused
//   spring3  a hard spring's error at the step's start, slots 0 to 3 (m)
// and each particle's contact two:
//   state0   (k_n, lambda_n, k_t, error at the start); k_n 0: no contact
//   state1   (lambda_t, 0)
uniform vec4 avbd;			// alpha, beta, gamma, k_start
uniform float k_max;
const ivec3 kSlots[6] = ivec3[6](ivec3(1, 0, 0), ivec3(0, 1, 0), ivec3(1, 1, 1), ivec3(1, -1, 1), ivec3(2, 0, 2), ivec3(0, 2, 2));
// kNeighbours[k]'s slot, and whether the particle owns it (else the neighbour does)
const int kSlotOf[12] = int[12](0, 1, 0, 1, 3, 2, 3, 2, 4, 5, 4, 5);
const int kOwnedBy[12] = int[12](1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1);
// slot s's k from spring1 and spring2
float slot_k(vec4 k03, vec4 k45, int s) { return s < 4 ? k03[s] : k45[s - 4]; }
