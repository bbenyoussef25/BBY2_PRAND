/* C binding of the Random123 Philox4x32-10 bijection (D. E. Shaw Research).
   out = philox4x32_10(ctr, key); all words are uint32 bit patterns. */
#include <stdint.h>
#include <Random123/philox.h>
void ca_philox4x32_10(const uint32_t ctr[4], const uint32_t key[2], uint32_t out[4])
{
    philox4x32_ctr_t c = {{ctr[0], ctr[1], ctr[2], ctr[3]}};
    philox4x32_key_t k = {{key[0], key[1]}};
    philox4x32_ctr_t r = philox4x32_R(10, c, k);
    out[0] = r.v[0]; out[1] = r.v[1]; out[2] = r.v[2]; out[3] = r.v[3];
}
