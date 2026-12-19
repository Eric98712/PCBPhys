/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef PCBPHYS_RECORDS_H
#define PCBPHYS_RECORDS_H
#include "export.h"
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Index ordinary KiCad (kicad_pcb ...) children without decoding atoms.
 * The input is UTF-8 without BOM. Returned offsets [begin,end) refer to
 * the input bytes. No pointers are retained. A nonzero return means the
 * caller must discard all offsets and parse the complete input instead.
 * Pass NULL/0 for offsets/capacity to query the required number of pairs.
 */
PCBPHYS_API int pcbphys_kicad_records(const char* input, size_t length, size_t* offsets,
                                      size_t capacity_pairs, size_t* pairs);
#ifdef __cplusplus
}
#endif
#endif
