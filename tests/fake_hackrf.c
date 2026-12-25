/* Stand-in for libhackrf in tests: no USB, no radio, transmits nothing.
 *
 * A thread of its own hands over blocks of 262144 bytes at the sample rate, like the USB
 * thread of the real library; byte n of the stream is (n / 1000) % 100. Every call is
 * written to the file FAKE_HACKRF_LOG. FAKE_HACKRF_FAIL=name lets that call fail,
 * FAKE_HACKRF_END=n ends the stream after n blocks. A block that is late by more than the
 * room of the real library (4 blocks) is lost and counted as a shortfall. */
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#define BLOCK 262144
#define ROOM 4

typedef struct { void *device; uint8_t *buffer; int buffer_length, valid_length;
                 void *rx_ctx, *tx_ctx; } transfer_t;
typedef int (*callback_t)(transfer_t *);
typedef struct { uint16_t requested_mode, request_flag;
                 uint32_t active_mode, m0_count, m4_count, num_shortfalls, longest_shortfall,
                          shortfall_limit, threshold, next_mode, error; } m0_t;

static double rate = 1e7;
static volatile int running, ended;
static volatile uint32_t shortfalls;
static callback_t callback;
static pthread_t thread;
static int device;

static int call(const char *name, double value) {
    const char *path = getenv("FAKE_HACKRF_LOG"), *fail = getenv("FAKE_HACKRF_FAIL");
    if (path) {
        FILE *f = fopen(path, "a");
        if (f) { fprintf(f, "%s %.0f\n", name, value); fclose(f); }
    }
    return fail && !strcmp(fail, name) ? -5 : 0;
}

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static void *stream(void *unused) {
    static uint8_t buffer[BLOCK];
    const char *end = getenv("FAKE_HACKRF_END");
    long last = end ? atol(end) : -1;
    double t0 = now(), period = BLOCK / 2 / rate;
    (void)unused;
    for (long n = 0; running; n++) {
        if (last >= 0 && n >= last) { ended = 1; break; }
        double wait = t0 + (n + 1) * period - now();
        if (wait > 0) usleep((useconds_t)(wait * 1e6));
        else if (-wait > ROOM * period) { shortfalls++; continue; }
        for (long i = 0; i < BLOCK; i++) buffer[i] = ((n * BLOCK + i) / 1000) % 100;
        transfer_t t = { &device, buffer, BLOCK, BLOCK, 0, 0 };
        if (callback(&t)) break;
    }
    return 0;
}

int hackrf_init(void) { return call("init", 0); }
int hackrf_exit(void) { return call("exit", 0); }
const char *hackrf_error_name(int code) { return code == -5 ? "HackRF not found" : "error"; }
const char *hackrf_library_release(void) { return "stand-in"; }
int hackrf_open_by_serial(const char *serial, void **out) {
    *out = &device;
    return call("open", serial ? strtod(serial, 0) : 0);
}
int hackrf_close(void *d) { (void)d; return call("close", 0); }
int hackrf_set_sample_rate(void *d, double v) { (void)d; rate = v; return call("rate", v); }
int hackrf_set_baseband_filter_bandwidth(void *d, uint32_t v) { (void)d; return call("filter", v); }
int hackrf_set_freq(void *d, uint64_t v) { (void)d; return call("freq", (double)v); }
int hackrf_set_amp_enable(void *d, uint8_t v) { (void)d; return call("amp", v); }
int hackrf_set_antenna_enable(void *d, uint8_t v) { (void)d; return call("antenna", v); }
int hackrf_set_lna_gain(void *d, uint32_t v) { (void)d; return call("lna", v); }
int hackrf_set_vga_gain(void *d, uint32_t v) { (void)d; return call("vga", v); }
int hackrf_start_rx(void *d, callback_t f, void *ctx) {
    (void)d; (void)ctx;
    int r = call("start_rx", 0);
    if (r) return r;
    callback = f; running = 1; ended = 0;
    return pthread_create(&thread, 0, stream, 0) ? -1001 : 0;
}
int hackrf_stop_rx(void *d) {
    (void)d;
    if (running) { running = 0; pthread_join(thread, 0); }
    return call("stop_rx", 0);
}
int hackrf_is_streaming(void *d) { (void)d; return running && !ended ? 1 : -1003; }
int hackrf_get_m0_state(void *d, m0_t *out) {
    (void)d;
    memset(out, 0, sizeof *out);
    out->num_shortfalls = shortfalls;
    out->longest_shortfall = shortfalls ? BLOCK : 0;
    return 0;
}
