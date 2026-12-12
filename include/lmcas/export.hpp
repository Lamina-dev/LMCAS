#pragma once

#if defined(LMCAS_KERNEL_STATIC_DEFINE)
#define LMCAS_KERNEL_API
#elif defined(_WIN32)
#if defined(LMCAS_KERNEL_BUILD)
#define LMCAS_KERNEL_API __declspec(dllexport)
#else
#define LMCAS_KERNEL_API __declspec(dllimport)
#endif
#else
#define LMCAS_KERNEL_API __attribute__((visibility("default")))
#endif

/* Public exception type identity must cross DSOs without exporting inline members.
 * Apple ARM64 may still emit hidden RTTI, marked for name-based comparison. */
#if defined(LMCAS_KERNEL_STATIC_DEFINE) || defined(_WIN32)
#define LMCAS_KERNEL_TYPE_API
#elif defined(__clang__)
#define LMCAS_KERNEL_TYPE_API __attribute__((type_visibility("default")))
#else
#define LMCAS_KERNEL_TYPE_API __attribute__((visibility("default")))
#endif
