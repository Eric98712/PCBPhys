/* SPDX-License-Identifier: GPL-3.0-only
 * One C99 entry point for the PCBPhys shared library. Use the caller-owned
 * buffers and status codes documented in the individual module headers.
 */
#ifndef PCBPHYS_CORE_H
#define PCBPHYS_CORE_H
#include "core/export.h"
#include "core/pcbphys_signal.h"
#include "core/pcbphys_coupling.h"
#include "core/records.h"
#include "field/pcbphys_field.h"
#include "dc/pcbphys_dc.h"
#include "loads/pcbphys_loads.h"
#include "pdn/pcbphys_scan.h"
#include "planes/pcbphys_planes.h"
#include "thermal/pcbphys_thermal.h"
#include "transients/pcbphys_transients.h"
#ifdef __cplusplus
extern "C" {
#endif
PCBPHYS_API uint32_t pcbphys_core_abi(void);
#ifdef __cplusplus
}
#endif
#endif
