// pulse_fw.ino — Topic 22 / B1 ground-truth pulse generator + on-rig meter.
// Target: ESP32-S3 (Arduino core 3.3.11 / ESP-IDF 5.x underneath).
//
// Version 1.2, 07-11-2026. Supersedes 1.1 (14-10), archived verbatim in
// ../pulse_fw_archive/1.1/. Compiled only; flashed in P2. Decision: CP0 #22 s.4, 07-11-2026.
// Exactly three lines of code change against 1.1:
//
//   1. FW_VERSION -> "pulse_fw-1.2".
//   2. PULSE_GPIO 4 -> 6. Bench 17/18-10-2026: a fault in the breadboard gate
//      network held GPIO4 near GND while it was driven high for ~9 plateaus of
//      2-3 s. Afterwards GPIO4, disconnected and loaded only by a DMM, reached
//      3.07 V against a 3.27 V rail -- the output stage is suspect. GPIO5 stays
//      reserved for the DS18B20 1-Wire bus; GPIO6 is the next pin on the same
//      header, not a strapping pin, not used by flash/PSRAM, USB, UART0 or I2C.
//   3. MAX_PULSE_US 60000 -> 300000, so that widths at and above the 68.10 ms
//      INA219 conversion window can be driven. MAX_DUTY_PCT (25 %), MAX_GAP_US,
//      MAX_PLATEAU_MS, PLATEAU_COOL_RATIO and WATCHDOG_MS are unchanged.
//
//   Timing code, protocol, INA219 handling: byte-for-byte as in 1.1. A PASS of
//   1.1 is NOT inherited: stage 0 is repeated in full after flashing 1.2.
//   The branch "coverage < 90 %" of the switching-term step is now named 1.3.
//
// Version 1.1, 14-10-2026. Supersedes 1.0 (21-09), which is archived verbatim
// in archive/pulse_fw-1.0.ino.txt.
//
// WHY 1.1 EXISTS — TWO REASONS, ONE OF THEM A BUG THAT 1.0 SHIPPED WITH
//
//   1. 1.0 MEASURED THE PULSE WIDTH WRONG. First flash, 14-10-2026, no load:
//        PULSE 1000  ->  PULSE,1,1000,85045,84045     (reply came back in 5 ms)
//      Five pulses gave 85037..85045 us. The reply latency alone proves the
//      line was not high for 85 ms. Cause: with ESP_TIMER_TASK dispatch the
//      pulse-end callback runs in the esp_timer task, which this core pins to
//      CPU0 (sdkconfig: CONFIG_ESP_TIMER_TASK_AFFINITY_CPU0), while loop() --
//      which latched the rising edge -- runs on CPU1 (CONFIG_ARDUINO_RUNNING_
//      CORE 1). The CCOUNT cycle counter is PER CORE and the two are not
//      synchronised, so meas_us was (fall on CPU0) - (rise on CPU1): an
//      arbitrary inter-core offset plus the pulse. Every meas_us, every
//      sum_meas_us and therefore every D_meas that 1.0 would have reported was
//      garbage. Bench step 2.2 caught it before any data were taken.
//
//      Fix: the pulse now ends in a real hardware-timer ISR (GPTimer, alarm
//      callback, handler in IRAM), allocated from setup() on the loop core, so
//      both edges are latched on the same core's CCOUNT. Defence in depth: both
//      ISR and loop record their core id, and every pulse is ALSO timed on the
//      global 1 us systimer (esp_timer_get_time, synchronised across cores);
//      if the two clocks disagree by more than PULSE_XCHECK_US the pulse is
//      reported as ERR,clock_mismatch and is not counted.
//      Dispatch is now reported as "gptimer_isr" (1.0 reported "task").
//
//   2. THE METER LIVES ON THE SAME BOARD. INA219 (I2C, SDA=GPIO8, SCL=GPIO9,
//      0x40) and DS18B20 (1-Wire, GPIO5) are read here so that one USB cable
//      carries both the pulse commands and the meter -- --pulse-port ==
//      --meter-port on the host. The INA219 is sampled by its own task on
//      CPU0, synchronised to the chip's conversion-ready flag (CNVR), and every
//      conversion is timestamped on the global systimer and kept in a ring
//      buffer. That lets the firmware answer the question the B2 ratio protocol
//      actually needs: "mean of the conversions that lie ENTIRELY inside the
//      last plateau / train" (MWIN), with the straddling conversions at both
//      edges excluded instead of silently diluting P_plat.
//
// REGISTER CONFIG — kept identical to the Deep3 / C2b rig (cfs-mcu/main/
// ina219.cc), so that the two data sets talk to each other:
//     CONFIG 0x3FFF : BRNG 32 V, PGA /8 (+-320 mV), BADC=SADC=128 avg
//                     (68.10 ms each), MODE 111 shunt+bus continuous
//     CAL    4096   : 0.1 ohm, CURRENT LSB 0.1 mA (only so the chip's own
//                     CURRENT/POWER registers mean something; this firmware
//                     computes I from the raw SHUNT register, LSB 10 uV,
//                     and an R_shunt that is a parameter -- RSHUNT -- because
//                     R_shunt is exactly what the bench is about to measure).
//   The POR value of CONFIG (expect 0x399F) is read BEFORE it is written and
//   reported, as in cfs-mcu: it is the evidence that the chip ACKed on its own.
//
// SERIAL PROTOCOL (115200 8N1, '\n' terminated). 1.0 commands unchanged except
// that PULSE lines gained a wall_us field and CONFIG gained fields at the end.
//   PING                     -> PONG,<fw>,<cpu_mhz>
//   CONFIG                   -> CONFIG,<gpio>,<cpu_mhz>,<watchdog_ms>,<dispatch>,
//                               <switch_corr_ns>,<switch_u_ns>,<max_plateau_ms>,
//                               <loop_core>,<isr_core>,<ina_ok>,<ina_cfg>,
//                               <r_shunt_ohm>,<t_sh_us>,<t_bus_us>,<n_ds18b20>
//   PULSE <us>               -> PULSE,<seq>,<req_us>,<meas_us>,<jitter_us>,<wall_us>
//   TRAIN <us> <n> <gap_us>  -> [n PULSE lines if VERBOSE 1], then
//                               TRAIN_DONE,<n>,<sum_meas_us>,<span_us>,<duty_ppm>
//   PLATEAU <ms>             -> PLATEAU_DONE,<req_ms>,<meas_us>
//   TWOWIDTH <us> <n> <gap>  -> TRAIN at us (window 0), TRAIN at 2us (window 1),
//                               TWOWIDTH_DONE,<us>,<2us>,<n>
//   OFF / STATUS             -> as 1.0
//   VERBOSE <0|1>            -> OK,verbose,<v>   (0: no per-pulse lines in trains;
//                               at 115200 baud a PULSE line costs ~3 ms of TX)
//   --- meter ---
//   I2CSCAN                  -> I2CSCAN,<n>,<addr>,<addr>...
//   METER                    -> METER,<n_conv>,<age_ms>,<vbus_V>,<vshunt_mV>,
//                               <I_mA>,<P_mW>,<raw_bus>,<raw_sh>,<sat>,<ovf>
//   MSTART                   -> OK,mstart,<t_us>        (free accumulator)
//   MREAD                    -> MREAD,<n>,<vbus_V>,<vsh_mV>,<I_mA>,<P_mW>,
//                               <n_sat>,<n_ovf>,<span_ms>,<r_shunt_ohm>
//   MWIN <0|1>               -> MWIN,<k>,<n_in>,<n_span>,<vbus_V>,<vsh_mV>,
//                               <I_mA>,<P_mW>,<n_sat>,<t0_us>,<t1_us>,<r_shunt_ohm>
//                               (conversions entirely inside the last
//                               PLATEAU/TRAIN = window 0, or TWOWIDTH 2w leg = 1)
//   MDUMP <ms>               -> MDUMP lines, one per conversion in the last <ms>:
//                               MD,<t_us>,<raw_bus>,<raw_sh>,<I_mA>  then MDUMP_DONE,<n>
//   INACFG <hex>             -> OK,inacfg,<readback>,<t_sh_us>,<t_bus_us>
//   RSHUNT <ohm>             -> OK,rshunt,<ohm>   (does not touch the chip)
//   TEMP                     -> TEMP,<n>,<rom>:<degC>,...   (-127 = read error)
//   OWPIN                    -> OWPIN,gpio5,pu=<0|1>,pd=<0|1>,<held_high|floating|held_low>
//
// SAFETY (unchanged from 1.0)
//   * 10k gate pull-down in HARDWARE keeps the MOSFET off while the MCU is in
//     reset. Never rely on software for that.
//   * MAX_PULSE_US / MAX_DUTY_PCT / MAX_PLATEAU_MS + PLATEAU_COOL_RATIO.
//   * Host-silence watchdog forces the load off after WATCHDOG_MS and latches.
//     NOTE (seen 14-10): the watchdog also runs from boot, so a host that opens
//     the port and waits > 2 s before its first command finds the board
//     latched and must send OFF first. That is intended.

#include <Arduino.h>
#include <Wire.h>
#include <OneWire.h>
#include <DallasTemperature.h>
#include "driver/gpio.h"
#include "driver/gptimer.h"
#include "esp_timer.h"
#include "esp_cpu.h"
#include "esp_err.h"
#include "freertos/FreeRTOS.h"
#include "freertos/semphr.h"

// ---------------------------------------------------------------- config ---
static const char *FW_VERSION  = "pulse_fw-1.2";
static const int   PULSE_GPIO  = 6;           // -> 100R -> MOSFET gate (1.1: GPIO4, retired)
static const int   I2C_SDA     = 8;
static const int   I2C_SCL     = 9;
static const uint8_t INA_ADDR  = 0x40;
static const uint32_t I2C_HZ   = 100000;      // cfs-mcu lesson: weak pull-ups
static const int   ONEWIRE_GPIO = 5;

static const uint32_t MIN_PULSE_US   = 100;
static const uint32_t MAX_PULSE_US   = 300000;  // 1.1: 60000
static const uint32_t MIN_GAP_US     = 1000;
static const uint32_t MAX_GAP_US     = 2000000;
static const uint32_t WATCHDOG_MS    = 2000;
static const uint32_t MAX_TRAIN_N    = 20000;
static const float    MAX_DUTY_PCT   = 25.0f;
static const uint32_t MAX_PLATEAU_MS = 60000;
static const uint32_t PLATEAU_COOL_RATIO = 1;
static const uint32_t PULSE_XCHECK_US = 5;    // CCOUNT vs systimer tolerance

// Switching term -- unchanged: 0 +/- 1000 ns is a BOUND, not a calibration.
// Replace only from TWOWIDTH (checklist 2.5), with date and method.
static const int32_t  SWITCH_CORR_NS = 0;
static const uint32_t SWITCH_U_NS    = 1000;

// INA219
static const uint16_t INA_CFG_RUN   = 0x3FFF;   // = cfs-mcu CFS_INA219_CONFIG_RUN
static const uint16_t INA_CFG_POR   = 0x399F;
static const uint16_t INA_CAL       = 4096;
static const int16_t  INA_SH_SAT    = 31990;    // PGA/8 full scale is 32000
static const uint32_t CNVR_LATENCY_US = 2500;   // poll period + I2C read, bound

// ---------------------------------------------------------------- state ----
static volatile uint32_t g_cyc_rise = 0, g_cyc_fall = 0;
static volatile int64_t  g_wall_rise = 0, g_wall_fall = 0;
static volatile bool     g_done = false;
static volatile int      g_isr_core = -1;
static gptimer_handle_t  g_gpt = nullptr;
static const char *g_dispatch = "none";
static int      g_loop_core = -1;
static uint32_t g_seq = 0, g_last_meas = 0, g_last_host_ms = 0;
static bool     g_latched = false;
static bool     g_verbose = true;
static uint32_t g_cpu_mhz = 240;
static uint64_t g_on_us_total = 0;
static int64_t  g_plateau_until_us = 0;

// activity windows for MWIN: [0] last PLATEAU/TRAIN (TWOWIDTH: w leg), [1] 2w leg
static int64_t g_win_t0[2] = {0, 0}, g_win_t1[2] = {0, 0};

// ---------------------------------------------------------------- pulse ----
static bool IRAM_ATTR pulse_end_isr(gptimer_handle_t t,
                                    const gptimer_alarm_event_data_t *,
                                    void *) {
  gpio_set_level((gpio_num_t)PULSE_GPIO, 0);
  g_cyc_fall  = esp_cpu_get_cycle_count();
  g_wall_fall = esp_timer_get_time();
  gptimer_stop(t);
  g_isr_core = xPortGetCoreID();
  g_done = true;
  return false;
}

static void load_off() { gpio_set_level((gpio_num_t)PULSE_GPIO, 0); }

static void wait_us(uint32_t us) {
  const int64_t t0 = esp_timer_get_time();
  if (us > 3000) {
    while ((uint32_t)(esp_timer_get_time() - t0) < us - 2000) delay(1);
  }
  while ((uint32_t)(esp_timer_get_time() - t0) < us) { }
}

// Fire one pulse. Returns measured GPIO on-time (us), 0 on failure; *err names it.
static uint32_t fire(uint32_t us, const char **err) {
  *err = nullptr;
  g_done = false;
  gptimer_set_raw_count(g_gpt, 0);
  gptimer_alarm_config_t a = {};
  a.alarm_count = (uint64_t)us;              // 1 MHz resolution
  a.flags.auto_reload_on_alarm = false;
  if (gptimer_set_alarm_action(g_gpt, &a) != ESP_OK) { *err = "alarm_cfg"; return 0; }
  noInterrupts();
  g_cyc_rise  = esp_cpu_get_cycle_count();
  g_wall_rise = esp_timer_get_time();
  gpio_set_level((gpio_num_t)PULSE_GPIO, 1);
  gptimer_start(g_gpt);
  interrupts();

  const uint32_t t0 = millis();
  const uint32_t lim = us / 1000 + 50;
  while (!g_done && (millis() - t0) < lim) { }
  if (!g_done) {
    load_off(); gptimer_stop(g_gpt);
    *err = "timer_did_not_fire"; return 0;
  }
  const uint32_t meas = (uint32_t)((g_cyc_fall - g_cyc_rise) / g_cpu_mhz);
  const int64_t  wall = g_wall_fall - g_wall_rise;
  if (g_isr_core != g_loop_core) { *err = "isr_on_other_core"; return 0; }
  if (llabs(wall - (int64_t)meas) > PULSE_XCHECK_US) { *err = "clock_mismatch"; return 0; }
  g_on_us_total += meas;
  return meas;
}

static void emit_pulse(uint32_t req_us, uint32_t meas_us) {
  Serial.printf("PULSE,%lu,%lu,%lu,%ld,%lld\n",
                (unsigned long)g_seq, (unsigned long)req_us,
                (unsigned long)meas_us, (long)((int32_t)meas_us - (int32_t)req_us),
                (long long)(g_wall_fall - g_wall_rise));
}

static bool run_train(uint32_t us, uint32_t n, uint32_t gap, int win) {
  const int64_t span0 = esp_timer_get_time();
  uint64_t sum = 0;
  int64_t first_rise = 0;
  for (uint32_t i = 0; i < n; i++) {
    g_seq++;
    const char *err;
    const uint32_t m = fire(us, &err);
    if (!m) { load_off(); Serial.printf("ERR,%s\n", err); return false; }
    if (i == 0) first_rise = g_wall_rise;
    g_last_meas = m;
    sum += m;
    if (g_verbose) emit_pulse(us, m);
    g_last_host_ms = millis();
    if (i + 1 < n) wait_us(gap);
  }
  g_win_t0[win] = first_rise;
  g_win_t1[win] = g_wall_fall;
  const uint64_t span = (uint64_t)(esp_timer_get_time() - span0);
  const uint32_t duty_ppm = span ? (uint32_t)((sum * 1000000ULL) / span) : 0;
  Serial.printf("TRAIN_DONE,%lu,%llu,%llu,%lu\n",
                (unsigned long)n, (unsigned long long)sum,
                (unsigned long long)span, (unsigned long)duty_ppm);
  return true;
}

// ---------------------------------------------------------------- INA219 ---
struct Conv { int64_t t; uint16_t bus; int16_t sh; };
static const int RING_N = 2048;                 // 2048 x 136 ms = 4.6 min
static Conv     g_ring[RING_N];
static volatile uint32_t g_ring_w = 0;          // total conversions ever
static SemaphoreHandle_t g_i2c_mtx = nullptr;
static portMUX_TYPE g_ring_mux = portMUX_INITIALIZER_UNLOCKED;
static bool     g_ina_ok = false;
static uint16_t g_ina_por = 0, g_ina_cfg = 0;
static float    g_r_shunt = 0.100f;             // nominal R100; RSHUNT overrides
static uint32_t g_t_sh_us = 68100, g_t_bus_us = 68100;
static bool     g_bus_conv = true, g_sh_conv = true;
static uint32_t g_ovf_total = 0;

// free accumulator (MSTART / MREAD)
static double   g_acc_bus = 0, g_acc_sh = 0, g_acc_prod = 0;
static uint32_t g_acc_n = 0, g_acc_sat = 0, g_acc_ovf = 0;
static int64_t  g_acc_t0 = 0;

static bool i2c_read16(uint8_t reg, uint16_t *v) {
  Wire.beginTransmission(INA_ADDR);
  Wire.write(reg);
  if (Wire.endTransmission(false) != 0) return false;
  if (Wire.requestFrom((int)INA_ADDR, 2) != 2) return false;
  *v = ((uint16_t)Wire.read() << 8) | Wire.read();
  return true;
}
static bool i2c_write16(uint8_t reg, uint16_t v) {
  Wire.beginTransmission(INA_ADDR);
  Wire.write(reg); Wire.write(v >> 8); Wire.write(v & 0xFF);
  return Wire.endTransmission() == 0;
}

static uint32_t adc_time_us(uint16_t code) {
  static const uint32_t res[4] = {84, 148, 276, 532};
  static const uint32_t avg[8] = {532, 1060, 2130, 4260, 8510, 17020, 34050, 68100};
  return (code & 0x8) ? avg[code & 7] : res[code & 3];
}
static void decode_cfg(uint16_t c) {
  g_t_bus_us = adc_time_us((c >> 7) & 0xF);
  g_t_sh_us  = adc_time_us((c >> 3) & 0xF);
  const uint16_t mode = c & 7;
  g_sh_conv  = (mode & 1) && (mode & 4);
  g_bus_conv = (mode & 2) && (mode & 4);
}

static bool ina_init() {
  if (xSemaphoreTake(g_i2c_mtx, pdMS_TO_TICKS(500)) != pdTRUE) return false;
  bool ok = i2c_read16(0x00, &g_ina_por);       // POR readback BEFORE writing
  ok = ok && i2c_write16(0x00, INA_CFG_RUN);
  ok = ok && i2c_read16(0x00, &g_ina_cfg) && g_ina_cfg == INA_CFG_RUN;
  ok = ok && i2c_write16(0x05, INA_CAL);
  xSemaphoreGive(g_i2c_mtx);
  if (ok) decode_cfg(g_ina_cfg);
  return ok;
}

static float sh_mV(int16_t raw)  { return raw * 0.01f; }          // 10 uV LSB
static float bus_V(uint16_t raw) { return (raw >> 3) * 0.004f; }  // 4 mV LSB

static void meter_task(void *) {
  for (;;) {
    vTaskDelay(1);
    if (!g_ina_ok) { vTaskDelay(pdMS_TO_TICKS(200)); continue; }
    if (xSemaphoreTake(g_i2c_mtx, pdMS_TO_TICKS(50)) != pdTRUE) continue;
    uint16_t bus = 0, sh = 0, pw = 0;
    bool ok = i2c_read16(0x02, &bus);
    if (ok && (bus & 0x2)) {                       // CNVR: new conversion
      const int64_t t = esp_timer_get_time();
      ok = i2c_read16(0x01, &sh) && i2c_read16(0x03, &pw);   // 0x03 clears CNVR
      xSemaphoreGive(g_i2c_mtx);
      if (!ok) continue;
      const int16_t s = (int16_t)sh;
      const bool sat = (s >= INA_SH_SAT || s <= -INA_SH_SAT);
      const bool ovf = bus & 0x1;
      portENTER_CRITICAL(&g_ring_mux);
      Conv &c = g_ring[g_ring_w % RING_N];
      c.t = t; c.bus = bus; c.sh = s;
      g_ring_w = g_ring_w + 1;
      const double vb = bus_V(bus), vs = sh_mV(s);
      g_acc_bus += vb; g_acc_sh += vs; g_acc_prod += vb * vs;
      g_acc_n++; if (sat) g_acc_sat++; if (ovf) { g_acc_ovf++; g_ovf_total++; }
      portEXIT_CRITICAL(&g_ring_mux);
    } else {
      xSemaphoreGive(g_i2c_mtx);
    }
  }
}

// Mean over conversions whose SHUNT integration interval lies entirely in [t0, t1].
// MODE 111 converts shunt then bus, so the shunt interval of a conversion that
// completed at t_done is [t_done - t_bus - t_sh, t_done - t_bus]; t_done is only
// known to within CNVR_LATENCY_US before the detection time, so the test is
// conservative at both ends.
static void win_stats(int64_t t0, int64_t t1, uint32_t *n_in, uint32_t *n_span,
                      double *vb, double *vs, double *prod, uint32_t *nsat) {
  *n_in = *n_span = *nsat = 0; *vb = *vs = *prod = 0;
  const int64_t t_bus = g_bus_conv ? g_t_bus_us : 0;
  const int64_t t_sh  = g_t_sh_us;
  portENTER_CRITICAL(&g_ring_mux);
  const uint32_t w = g_ring_w;
  const uint32_t lo = (w > RING_N) ? w - RING_N : 0;
  for (uint32_t i = lo; i < w; i++) {
    const Conv &c = g_ring[i % RING_N];
    if (c.t < t0 || c.t > t1 + t_bus + t_sh + CNVR_LATENCY_US) continue;
    (*n_span)++;
    const int64_t sh_start = c.t - CNVR_LATENCY_US - t_bus - t_sh;
    const int64_t sh_end   = c.t - t_bus;
    if (sh_start < t0 || sh_end > t1) continue;
    const double b = bus_V(c.bus), s = sh_mV(c.sh);
    *vb += b; *vs += s; *prod += b * s; (*n_in)++;
    if (c.sh >= INA_SH_SAT || c.sh <= -INA_SH_SAT) (*nsat)++;
  }
  portEXIT_CRITICAL(&g_ring_mux);
}

// ---------------------------------------------------------------- DS18B20 --
static OneWire g_ow(ONEWIRE_GPIO);
static DallasTemperature g_ds(&g_ow);
static int g_n_ds = 0;

// ---------------------------------------------------------------- setup ----
void setup() {
  Serial.begin(115200);
  pinMode(PULSE_GPIO, OUTPUT);
  load_off();
  g_cpu_mhz = getCpuFrequencyMhz();
  g_loop_core = xPortGetCoreID();

  // GPTimer, 1 MHz, alarm ISR. The interrupt is allocated by
  // gptimer_register_event_callbacks() on the CALLING core -- i.e. here, the
  // loop core -- which is the whole point (see header, reason 1).
  gptimer_config_t tc = {};
  tc.clk_src = GPTIMER_CLK_SRC_DEFAULT;
  tc.direction = GPTIMER_COUNT_UP;
  tc.resolution_hz = 1000000;
  tc.intr_priority = 3;
  gptimer_event_callbacks_t cbs = {};
  cbs.on_alarm = pulse_end_isr;
  if (gptimer_new_timer(&tc, &g_gpt) == ESP_OK &&
      gptimer_register_event_callbacks(g_gpt, &cbs, nullptr) == ESP_OK &&
      gptimer_enable(g_gpt) == ESP_OK) {
    g_dispatch = "gptimer_isr";
  } else {
    g_gpt = nullptr;
  }

  g_i2c_mtx = xSemaphoreCreateMutex();
  Wire.begin(I2C_SDA, I2C_SCL, I2C_HZ);
  g_ina_ok = ina_init();
  xTaskCreatePinnedToCore(meter_task, "ina219", 4096, nullptr, 2, nullptr,
                          g_loop_core == 1 ? 0 : 1);

  g_ds.begin();
  g_ds.setResolution(12);
  g_n_ds = g_ds.getDeviceCount();

  g_last_host_ms = millis();
  Serial.printf("READY,%s,%lu,%s\n", FW_VERSION, (unsigned long)g_cpu_mhz, g_dispatch);
  if (!g_gpt) Serial.println("ERR,timer_create_failed");
  Serial.printf("INA219,%s,por=0x%04X,cfg=0x%04X\n", g_ina_ok ? "ok" : "FAIL",
                g_ina_por, g_ina_cfg);
  Serial.printf("DS18B20,%d\n", g_n_ds);
}

// ---------------------------------------------------------------- helpers --
static uint32_t arg_u32(const String &line, int from) {
  return (uint32_t)line.substring(from).toInt();
}

static void print_mean(const char *tag, uint32_t n, double vb, double vs,
                       double prod) {
  const double mvb = n ? vb / n : 0, mvs = n ? vs / n : 0, mp = n ? prod / n : 0;
  // I [mA] = Vsh[mV] / R ; P [mW] = mean(Vbus * Vsh) / R
  Serial.printf("%s%.4f,%.4f,%.4f,%.4f", tag, mvb, mvs, mvs / g_r_shunt, mp / g_r_shunt);
}

// ---------------------------------------------------------------- loop -----
void loop() {
  if (millis() - g_last_host_ms > WATCHDOG_MS) {
    if (!g_latched) {
      load_off();
      g_latched = true;
      Serial.println("WATCHDOG,load_off");
    }
  }

  if (!Serial.available()) return;
  String line = Serial.readStringUntil('\n');
  line.trim();
  if (!line.length()) return;
  g_last_host_ms = millis();

  if (line == "PING") {
    Serial.printf("PONG,%s,%lu\n", FW_VERSION, (unsigned long)g_cpu_mhz);

  } else if (line == "CONFIG") {
    Serial.printf("CONFIG,%d,%lu,%lu,%s,%ld,%lu,%lu,%d,%d,%d,0x%04X,%.5f,%lu,%lu,%d\n",
                  PULSE_GPIO, (unsigned long)g_cpu_mhz, (unsigned long)WATCHDOG_MS,
                  g_dispatch, (long)SWITCH_CORR_NS, (unsigned long)SWITCH_U_NS,
                  (unsigned long)MAX_PLATEAU_MS, g_loop_core, (int)g_isr_core,
                  g_ina_ok ? 1 : 0, g_ina_cfg, g_r_shunt,
                  (unsigned long)g_t_sh_us, (unsigned long)(g_bus_conv ? g_t_bus_us : 0),
                  g_n_ds);

  } else if (line == "OFF") {
    load_off();
    g_latched = false;
    Serial.println("OK,off");

  } else if (line == "STATUS") {
    Serial.printf("STATUS,%lu,%lu,%d,%llu\n", (unsigned long)g_seq,
                  (unsigned long)g_last_meas, g_latched ? 1 : 0,
                  (unsigned long long)g_on_us_total);

  } else if (line.startsWith("VERBOSE ")) {
    g_verbose = arg_u32(line, 8) != 0;
    Serial.printf("OK,verbose,%d\n", g_verbose ? 1 : 0);

  } else if (line.startsWith("PULSE ")) {
    if (g_latched) { Serial.println("ERR,latched_send_OFF"); return; }
    if (!g_gpt)    { Serial.println("ERR,no_timer"); return; }
    const uint32_t us = arg_u32(line, 6);
    if (us < MIN_PULSE_US || us > MAX_PULSE_US) {
      Serial.printf("ERR,width_out_of_range,%lu\n", (unsigned long)us); return;
    }
    g_seq++;
    const char *err;
    g_last_meas = fire(us, &err);
    if (!g_last_meas) { Serial.printf("ERR,%s\n", err); return; }
    g_win_t0[0] = g_wall_rise; g_win_t1[0] = g_wall_fall;
    emit_pulse(us, g_last_meas);

  } else if (line.startsWith("TRAIN ") || line.startsWith("TWOWIDTH ")) {
    const bool two = line.startsWith("TWOWIDTH ");
    const int head = two ? 9 : 6;
    if (g_latched) { Serial.println("ERR,latched_send_OFF"); return; }
    if (!g_gpt)    { Serial.println("ERR,no_timer"); return; }
    int s1 = line.indexOf(' ', head);
    int s2 = (s1 < 0) ? -1 : line.indexOf(' ', s1 + 1);
    if (s1 < 0 || s2 < 0) { Serial.println("ERR,needs_3_args"); return; }
    const uint32_t us  = (uint32_t)line.substring(head, s1).toInt();
    const uint32_t n   = (uint32_t)line.substring(s1 + 1, s2).toInt();
    const uint32_t gap = (uint32_t)line.substring(s2 + 1).toInt();
    const uint32_t us_max_used = two ? 2 * us : us;
    if (us < MIN_PULSE_US || us_max_used > MAX_PULSE_US) {
      Serial.println("ERR,width_out_of_range"); return;
    }
    if (!n || n > MAX_TRAIN_N) { Serial.println("ERR,n_out_of_range"); return; }
    if (gap < MIN_GAP_US || gap > MAX_GAP_US) { Serial.println("ERR,gap_out_of_range"); return; }
    const float duty = 100.0f * (float)us_max_used / (float)(us_max_used + gap);
    if (duty > MAX_DUTY_PCT) {
      Serial.printf("ERR,duty_%.1f_exceeds_%.1f\n", duty, MAX_DUTY_PCT); return;
    }
    if (!run_train(us, n, gap, 0)) return;
    if (two) {
      wait_us(gap);
      if (!run_train(2 * us, n, gap, 1)) return;
      Serial.printf("TWOWIDTH_DONE,%lu,%lu,%lu\n", (unsigned long)us,
                    (unsigned long)(2 * us), (unsigned long)n);
    }

  } else if (line.startsWith("PLATEAU ")) {
    if (g_latched) { Serial.println("ERR,latched_send_OFF"); return; }
    const uint32_t ms = arg_u32(line, 8);
    if (!ms || ms > MAX_PLATEAU_MS) {
      Serial.printf("ERR,plateau_out_of_range,%lu\n", (unsigned long)ms); return;
    }
    const int64_t now = esp_timer_get_time();
    if (now < g_plateau_until_us) {
      Serial.printf("ERR,plateau_cooldown,%lld_us_left\n",
                    (long long)(g_plateau_until_us - now));
      return;
    }
    const uint32_t cyc0 = esp_cpu_get_cycle_count();
    gpio_set_level((gpio_num_t)PULSE_GPIO, 1);
    const int64_t t0 = esp_timer_get_time();
    while ((uint32_t)((esp_timer_get_time() - t0) / 1000) < ms) {
      g_last_host_ms = millis();
      delay(1);
    }
    load_off();
    const int64_t t1 = esp_timer_get_time();
    const uint32_t meas = (uint32_t)((esp_cpu_get_cycle_count() - cyc0) / g_cpu_mhz);
    g_win_t0[0] = t0; g_win_t1[0] = t1;
    g_on_us_total += meas;
    g_plateau_until_us = t1 + (int64_t)meas * PLATEAU_COOL_RATIO;
    Serial.printf("PLATEAU_DONE,%lu,%lu\n", (unsigned long)ms, (unsigned long)meas);

  // ------------------------------------------------------------ meter -----
  } else if (line == "I2CSCAN") {
    String out; int n = 0;
    if (xSemaphoreTake(g_i2c_mtx, pdMS_TO_TICKS(500)) == pdTRUE) {
      for (uint8_t a = 0x08; a <= 0x77; a++) {
        Wire.beginTransmission(a);
        if (Wire.endTransmission() == 0) { n++; out += ",0x"; out += String(a, HEX); }
      }
      xSemaphoreGive(g_i2c_mtx);
    }
    Serial.printf("I2CSCAN,%d%s\n", n, out.c_str());
    if (n && !g_ina_ok) {                       // sensor appeared later: retry init
      g_ina_ok = ina_init();
      Serial.printf("INA219,%s,por=0x%04X,cfg=0x%04X\n", g_ina_ok ? "ok" : "FAIL",
                    g_ina_por, g_ina_cfg);
    }

  } else if (line == "METER") {
    if (!g_ina_ok) { Serial.println("ERR,ina219_not_ready"); return; }
    portENTER_CRITICAL(&g_ring_mux);
    const uint32_t w = g_ring_w;
    Conv c = w ? g_ring[(w - 1) % RING_N] : Conv{0, 0, 0};
    portEXIT_CRITICAL(&g_ring_mux);
    if (!w) { Serial.println("ERR,no_conversion_yet"); return; }
    const float vb = bus_V(c.bus), vs = sh_mV(c.sh);
    Serial.printf("METER,%lu,%lld,%.4f,%.3f,%.3f,%.3f,0x%04X,%d,%d,%d\n",
                  (unsigned long)w, (long long)((esp_timer_get_time() - c.t) / 1000),
                  vb, vs, vs / g_r_shunt, vb * vs / g_r_shunt, c.bus, c.sh,
                  (c.sh >= INA_SH_SAT || c.sh <= -INA_SH_SAT) ? 1 : 0, c.bus & 1);

  } else if (line == "MSTART") {
    portENTER_CRITICAL(&g_ring_mux);
    g_acc_bus = g_acc_sh = g_acc_prod = 0; g_acc_n = g_acc_sat = g_acc_ovf = 0;
    g_acc_t0 = esp_timer_get_time();
    portEXIT_CRITICAL(&g_ring_mux);
    Serial.printf("OK,mstart,%lld\n", (long long)g_acc_t0);

  } else if (line == "MREAD") {
    portENTER_CRITICAL(&g_ring_mux);
    const uint32_t n = g_acc_n, ns = g_acc_sat, no = g_acc_ovf;
    const double b = g_acc_bus, s = g_acc_sh, p = g_acc_prod;
    portEXIT_CRITICAL(&g_ring_mux);
    Serial.printf("MREAD,%lu,", (unsigned long)n);
    print_mean("", n, b, s, p);
    Serial.printf(",%lu,%lu,%lld,%.5f\n", (unsigned long)ns, (unsigned long)no,
                  (long long)((esp_timer_get_time() - g_acc_t0) / 1000), g_r_shunt);

  } else if (line.startsWith("MWIN")) {
    const int k = (line.length() > 5 && line.substring(5).toInt() == 1) ? 1 : 0;
    uint32_t n_in, n_span, nsat; double vb, vs, pr;
    win_stats(g_win_t0[k], g_win_t1[k], &n_in, &n_span, &vb, &vs, &pr, &nsat);
    Serial.printf("MWIN,%d,%lu,%lu,", k, (unsigned long)n_in, (unsigned long)n_span);
    print_mean("", n_in, vb, vs, pr);
    Serial.printf(",%lu,%lld,%lld,%.5f\n", (unsigned long)nsat,
                  (long long)g_win_t0[k], (long long)g_win_t1[k], g_r_shunt);

  } else if (line.startsWith("MDUMP ")) {
    const int64_t since = esp_timer_get_time() - (int64_t)arg_u32(line, 6) * 1000;
    uint32_t n = 0;
    const uint32_t w = g_ring_w;
    const uint32_t lo = (w > RING_N) ? w - RING_N : 0;
    for (uint32_t i = lo; i < w; i++) {
      Conv c;
      portENTER_CRITICAL(&g_ring_mux); c = g_ring[i % RING_N]; portEXIT_CRITICAL(&g_ring_mux);
      if (c.t < since) continue;
      Serial.printf("MD,%lld,0x%04X,%d,%.3f\n", (long long)c.t, c.bus, c.sh,
                    sh_mV(c.sh) / g_r_shunt);
      n++;
    }
    Serial.printf("MDUMP_DONE,%lu\n", (unsigned long)n);

  } else if (line.startsWith("INACFG ")) {
    const uint16_t v = (uint16_t)strtoul(line.substring(7).c_str(), nullptr, 16);
    uint16_t rb = 0; bool ok = false;
    if (xSemaphoreTake(g_i2c_mtx, pdMS_TO_TICKS(500)) == pdTRUE) {
      ok = i2c_write16(0x00, v) && i2c_read16(0x00, &rb) && i2c_write16(0x05, INA_CAL);
      xSemaphoreGive(g_i2c_mtx);
    }
    if (!ok) { Serial.println("ERR,inacfg_failed"); return; }
    g_ina_cfg = rb; decode_cfg(rb);
    Serial.printf("OK,inacfg,0x%04X,%lu,%lu\n", rb, (unsigned long)g_t_sh_us,
                  (unsigned long)(g_bus_conv ? g_t_bus_us : 0));

  } else if (line.startsWith("RSHUNT ")) {
    const float r = line.substring(7).toFloat();
    if (!(r > 0.001f && r < 100.0f)) { Serial.println("ERR,rshunt_out_of_range"); return; }
    g_r_shunt = r;
    Serial.printf("OK,rshunt,%.5f\n", g_r_shunt);

  } else if (line == "TEMP") {
    g_ds.begin();                                // re-enumerate: sensors may be added
    g_n_ds = g_ds.getDeviceCount();
    g_ds.requestTemperatures();                  // blocks ~750 ms at 12 bit
    g_last_host_ms = millis();
    Serial.printf("TEMP,%d", g_n_ds);
    for (int i = 0; i < g_n_ds; i++) {
      DeviceAddress a;
      if (!g_ds.getAddress(a, i)) { Serial.print(",?:-127"); continue; }
      Serial.print(",");
      for (int j = 0; j < 8; j++) Serial.printf("%02X", a[j]);
      Serial.printf(":%.4f", g_ds.getTempC(a));
    }
    Serial.println();

  } else if (line == "OWPIN") {
    // Electrical triage for "TEMP,0" (same idea as cfs_ina219_pin_test): read the
    // 1-Wire line as a plain input with the internal pull-up, then pull-down.
    //   pu=1 pd=1 -> held HIGH externally: 4.7k pull-up present, line idle OK
    //   pu=1 pd=0 -> floating: no pull-up and/or sensor not connected to GPIO5
    //   pu=0 pd=0 -> held LOW: DQ shorted to GND, or sensor reversed / dead
    pinMode(ONEWIRE_GPIO, INPUT_PULLUP);   delay(20); const int pu = digitalRead(ONEWIRE_GPIO);
    pinMode(ONEWIRE_GPIO, INPUT_PULLDOWN); delay(20); const int pd = digitalRead(ONEWIRE_GPIO);
    pinMode(ONEWIRE_GPIO, INPUT);
    Serial.printf("OWPIN,gpio%d,pu=%d,pd=%d,%s\n", ONEWIRE_GPIO, pu, pd,
                  (pu && pd) ? "held_high" : (pu && !pd) ? "floating" :
                  (!pu && !pd) ? "held_low" : "odd");

  } else {
    Serial.println("ERR,unknown_command");
  }
}
