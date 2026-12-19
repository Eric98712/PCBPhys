/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef PCBPHYS_CORE_EXPORT_H
#define PCBPHYS_CORE_EXPORT_H
#ifndef PCBPHYS_API
#if defined(_WIN32) && defined(PCBPHYS_EXPORT)
#define PCBPHYS_API __declspec(dllexport)
#elif defined(__GNUC__) && !defined(_WIN32)
#define PCBPHYS_API __attribute__((visibility("default")))
#else
#define PCBPHYS_API
#endif
#endif
#endif
