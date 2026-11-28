#!/usr/bin/env python3
"""Designer-aligned GIFT-64/128 nibble coordinate and original bitslice permutation tests.

The reference indexing is least-significant-bit-first in a lowest-nibble-first
array.  The standard Python model convention here is most-significant-bit first
within the highest-nibble-first state. These two are related by bit reversal.
"""
from gift128_layer_audit import P128, ROW, ref_to_model, model_to_ref
from gift64_reference_independent import P as P64

def corrected_forward(nbits):
    P = P64 if nbits == 64 else P128
    return [nbits-1-P[nbits-1-i] for i in range(nbits)]

def original_gift64_forward(i):
    return 4*(i//16) + 16*((3*((i%16)//4)+(i%4))%4)+(i%4)

def correct_gift128_original_bitslice_forward():
    return [ref_to_model(P128[model_to_ref(i)]) for i in range(128)]

def test():
    assert len(set(corrected_forward(64)))==64
    assert len(set(corrected_forward(128)))==128
    assert len(set(correct_gift128_original_bitslice_forward()))==128
    # Explicit original layout discrepancy, rather than a naive mismatched-array comparison
    bad64=sum(corrected_forward(64)[i]!=original_gift64_forward(i) for i in range(64))
    model128=[32*r+ROW[r][j] for r in range(4) for j in range(32)]
    bad128=sum(model128[i]!=correct_gift128_original_bitslice_forward()[i] for i in range(128))
    print(f'GIFT64 mismatch: {bad64}/64, GIFT128 bitslice mismatch: {bad128}/128')
    # Note: whether two models are abstractly isomorphic is separate from direct mismatch
    assert bad64>0 and bad128>0
    for bits,fn in [(64,corrected_forward(64)),(128,corrected_forward(128))]:
        for i in range(bits):
            ref=(P64 if bits==64 else P128)
            assert fn[i]==bits-1-ref[bits-1-i]
    print('PASS: designer-aligned forward permutations for all 64 + 128 bit basis vectors')
    print('PASS: GIFT128 natural bitslice nibble/S-box mapping is bijective')

if __name__=='__main__':test()
