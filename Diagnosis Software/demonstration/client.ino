/* ESP32-S3 prototype sketch for Aechmi (24h, every 2 hours, 2 electrodes).
   - Uses EmStat via UART (MethodSCRIPT)
   - Uses 1.3" I2C OLED (SSD1306)
   - WPS-first time + stored credentials via Preferences
   - Battery monitoring via ADC and a voltage divider
   - Start button and Power button
   - Sends DPV MethodSCRIPT to EmStat, parses PEAK:<value> response
*/

#include <Arduino.h>
#include <WiFi.h>
#include <Preferences.h>
#include <Wire.h>
#include <Adafruit_GFX.h>
#include <Adafruit_SSD1306.h>
#include <HTTPClient.h>

Preferences prefs;

// --------------------- configurable pins ---------------------
#define EMSTAT_RX_PIN 16   // connect to EmStat TX
#define EMSTAT_TX_PIN 17   // connect to EmStat RX
#define EMSTAT_BAUD   115200

#define SDA_PIN 21
#define SCL_PIN 22

#define POWER_BUTTON_PIN 13  // momentary: toggle on/off (handled in software)
#define START_BUTTON_PIN 14  // start measurement

#define BAT_ADC_PIN 35       // ensure voltage divider to map 0-4.2V to ADC range

// --------------------- display ---------------------
#define SCREEN_WIDTH 128
#define SCREEN_HEIGHT 64
Adafruit_SSD1306 display(SCREEN_WIDTH, SCREEN_HEIGHT, &Wire);

// --------------------- server ---------------------
const char* serverUrl = "http://YOUR.SERVER.IP:5000/diagnose"; // set to server IP and endpoint

// --------------------- other settings ---------------------
const float BATTERY_FULL_V = 4.20;
const float BATTERY_EMPTY_V = 3.00;
const int   BATTERY_READ_SAMPLES = 8;

bool deviceOn = true;   // toggled by power button (software-level)
bool wifiConnected = false;

unsigned long lastMeasurementMillis = 0;
int measurementCount = 0;
const int measurementsTotal = 12;     // 12 measurements (every 2 hours => 24 hours)
const unsigned long measurementIntervalMs = 2UL * 60UL * 60UL * 1000UL; // 2 hours

// --------------------- helper prototypes ---------------------
float readBatteryVoltage();
int getBatteryPercent();
void displayStatus(const char* line1, const char* line2 = nullptr, const char* line3 = nullptr);
bool tryConnectWithStoredCredentials();
bool setupWifiWPS();
void saveCredentials(const String& ssid, const String& password);
String runDPVandGetPeak(int channel); // sends MethodSCRIPT and waits for PEAK:...
void sendResultsAndDisplay(const String& peakA, const String& peakB);
void selectElectrode(int channel);
bool startButtonPressed();
bool powerButtonPressed();
void checkButtons();

// --------------------- MethodSCRIPT DPV script (as a single string) ---------------------
const char* methodscript_dpv = R"ms(
# DPV + peak detection script
var i
var pot
var current
var temp
var peak
array currents 201i
store_var i 0i ja
meas_loop_dpv pot current -500m 500m 10m 20m 5m 100m
  array_set currents i current
  pck_start
  pck_add pot
  pck_add current
  pck_end
  add_var i 1i
endloop
store_var peak -999999m ja
store_var i 0i ja
loop i < 201
  array_get currents i temp
  if temp > peak
    copy_var temp peak
  endif
  add_var i 1i
endloop
send_string f"PEAK:{peak}"
)ms";

// --------------------- setup ---------------------
void setup() {
  Serial.begin(115200);
  delay(100);

  // Setup UART to EmStat (Serial2)
  Serial2.begin(EMSTAT_BAUD, SERIAL_8N1, EMSTAT_RX_PIN, EMSTAT_TX_PIN);
  Serial.println("Serial2 started to EmStat.");

  // Buttons
  pinMode(POWER_BUTTON_PIN, INPUT_PULLUP);
  pinMode(START_BUTTON_PIN, INPUT_PULLUP);

  // I2C / display
  Wire.begin(SDA_PIN, SCL_PIN);
  if (!display.begin(SSD1306_SWITCHCAPVCC, 0x3C)) {
    Serial.println("SSD1306 allocation failed");
  }
  display.clearDisplay();
  display.display();

  // Preferences for WiFi creds
  prefs.begin("wifi", false);

  // Show initial screen
  displayStatus("Aechmi", "Booting...", nullptr);

  // Try stored WiFi credentials first
  wifiConnected = tryConnectWithStoredCredentials();
  if (!wifiConnected) {
    // Try WPS as fallback
    wifiConnected = setupWifiWPS();
  }

  // Display final status
  if (wifiConnected) displayStatus("WiFi: Connected", nullptr, nullptr);
  else displayStatus("No network", nullptr, nullptr);

  lastMeasurementMillis = millis(); // start timer (first measurement triggered manually)
  measurementCount = 0;
}

// --------------------- loop ---------------------
void loop() {
  if (!deviceOn) {
    // device 'soft' off: show minimal screen, wait for power button long press to turn on
    display.clearDisplay();
    display.setTextSize(1);
    display.setTextColor(SSD1306_WHITE);
    display.setCursor(0, 0);
    display.println("Aechmi - Standby");
    display.display();
    delay(500);
    if (powerButtonPressed()) {
      // toggle on
      deviceOn = true;
      displayStatus("Power on", nullptr, nullptr);
      delay(300);
    }
    return;
  }

  // check buttons
  checkButtons();

  // update status bar
  int battPct = getBatteryPercent();
  char statusLine[64];
  snprintf(statusLine, sizeof(statusLine), "Batt: %d%%  WiFi:%s", battPct, WiFi.isConnected() ? "Y" : "N");
  displayStatus("Aechmi", statusLine, nullptr);

  // If start button pressed and conditions met, start measurement cycle (manual start)
  if (startButtonPressed()) {
    // check conditions
    if (!WiFi.isConnected()) {
      displayStatus("No network", "Start blocked", nullptr);
      delay(1000);
    } else if (battPct < 10) {
      displayStatus("Low battery", "Start blocked", nullptr);
      delay(1000);
    } else {
      // start measurement sequence of 12 cycles at 2-hour interval.
      // For the fast prototype we can perform only one measurement immediately and rely on millis() timer for repeated cycles.
      displayStatus("Starting", "Measurement sequence", nullptr);
      delay(300);
      // we run the measurement immediately now and set timer for next run in 2 hours
      measurementCount = 0;
      lastMeasurementMillis = millis() - measurementIntervalMs; // force immediate measurement
    }
  }

  // Measurement scheduling
  if (measurementCount < measurementsTotal && (millis() - lastMeasurementMillis >= measurementIntervalMs)) {
    // sanity checks before each measurement
    if (!WiFi.isConnected()) {
      displayStatus("No network", "Waiting for WiFi", nullptr);
      // attempt reconnect
      if (!tryConnectWithStoredCredentials()) setupWifiWPS();
      delay(2000);
      return;
    }
    int batt = getBatteryPercent();
    if (batt < 10) {
      displayStatus("Low battery", "Measurement skipped", nullptr);
      delay(2000);
      return;
    }

    // --- perform measurement for electrode A ---
    displayStatus("Measurement", "Electrode 1 (A)", nullptr);
    selectElectrode(1); // implement in hardware: switch MUX / route to WE1
    String peakA = runDPVandGetPeak(1); // sends MethodSCRIPT and reads PEAK: value
    if (peakA.length() == 0) {
      displayStatus("Error", "No peak from EmStat", nullptr);
      delay(2000);
    }

    // --- electrode B ---
    displayStatus("Measurement", "Electrode 2 (B)", nullptr);
    selectElectrode(2);
    String peakB = runDPVandGetPeak(2);
    if (peakB.length() == 0) {
      displayStatus("Error", "No peak from EmStat", nullptr);
      delay(2000);
    }

    // send results to server and display diagnosis
    sendResultsAndDisplay(peakA, peakB);

    measurementCount++;
    lastMeasurementMillis = millis();
  }

  // small loop delay
  delay(200);
}

// --------------------- helpers ---------------------

void displayStatus(const char* line1, const char* line2, const char* line3) {
  display.clearDisplay();
  display.setTextSize(1);
  display.setTextColor(SSD1306_WHITE);
  display.setCursor(0, 0);
  display.println(line1);
  if (line2) display.println(line2);
  if (line3) display.println(line3);
  display.display();
}

float readBatteryVoltage() {
  // Read ADC multiple samples and average
  uint32_t sum = 0;
  for (int i = 0; i < BATTERY_READ_SAMPLES; ++i) {
    sum += analogRead(BAT_ADC_PIN);
    delay(5);
  }
  float avg = (float)sum / BATTERY_READ_SAMPLES;
  // Convert to voltage:
  // For ESP32 ADC: analogRead returns 0..4095 for 0..Vref (3.3V default in Arduino core)
  float v = (avg / 4095.0f) * 3.3f;
  v *= 2.0f;
  return v;
}

int getBatteryPercent() {
  float v = readBatteryVoltage();
  if (v >= BATTERY_FULL_V) return 100;
  if (v <= BATTERY_EMPTY_V) return 0;
  return (int)( (v - BATTERY_EMPTY_V) / (BATTERY_FULL_V - BATTERY_EMPTY_V) * 100.0f );
}

// Try to connect with stored credentials in Preferences
bool tryConnectWithStoredCredentials() {
  String ssid = prefs.getString("ssid", "");
  String pw   = prefs.getString("password", "");
  if (ssid.length() == 0) return false;
  WiFi.mode(WIFI_STA);
  WiFi.begin(ssid.c_str(), pw.c_str());
  unsigned long start = millis();
  while ((millis() - start) < 15000) {
    if (WiFi.status() == WL_CONNECTED) {
      Serial.printf("Connected to stored SSID: %s\n", ssid.c_str());
      displayStatus("WiFi", ssid.c_str(), nullptr);
      return true;
    }
    delay(500);
  }
  Serial.println("Stored credentials failed.");
  return false;
}

// Setup WPS (this is router-dependent; many routers support push-button WPS)
bool setupWifiWPS() {
  // For simplicity: inform user to press router WPS and a local button (manual)
  displayStatus("WPS", "Press router WPS", "then press Start");
  // Wait for user to press START_BUTTON_PIN to trigger WPS
  unsigned long start = millis();
  while (millis() - start < 60000) { // wait up to 60s for manual trigger
    if (digitalRead(START_BUTTON_PIN) == LOW) {
      // begin WPS
      WiFi.mode(WIFI_STA);
      // Use ESP32 WPS API
      bool ok = WiFi.beginWPSConfig(); // note: Arduino-ESP32 has wifi.beginWPSConfig() on some cores
      if (!ok) {
        displayStatus("WPS failed", "Cannot start WPS", nullptr);
        return false;
      }
      unsigned long t0 = millis();
      while (millis() - t0 < 60000) {
        if (WiFi.status() == WL_CONNECTED) {
          // store creds (if WiFi library exposes them; if not, user must enter)
          prefs.putString("ssid", WiFi.SSID());
          displayStatus("WPS OK", WiFi.SSID().c_str(), nullptr);
          return true;
        }
        delay(500);
      }
    }
    delay(100);
  }
  return false;
}

void saveCredentials(const String& ssid, const String& password) {
  prefs.putString("ssid", ssid);
  prefs.putString("password", password);
}

// Send the MethodSCRIPT to EmStat over Serial2 and parse the PEAK: reply
String runDPVandGetPeak(int channel) {
  // Send script
  Serial.printf("Sending MethodSCRIPT to EmStat (channel %d)...\n", channel);
  Serial2.print(methodscript_dpv);
  Serial2.print("\n"); // ensure terminator

  // Wait for response lines from EmStat and look for "PEAK:"
  unsigned long tstart = millis();
  String line;
  while (millis() - tstart < 30000) { // 30 s timeout
    while (Serial2.available()) {
      char c = (char)Serial2.read();
      if (c == '\n' || c == '\r') {
        if (line.length() > 0) {
          Serial.printf("EmStat line: %s\n", line.c_str());
          if (line.startsWith("PEAK:")) {
            // PEAK format example: PEAK:12.345m or PEAK:0.000123a (depending on instrument metadata)
            return line.substring(5); // return the text after "PEAK:"
          }
          // other lines might be pck binary tags, etc. we ignore for now
        }
        line = "";
      } else {
        line += c;
      }
    }
    delay(10);
  }
  Serial.println("Timeout waiting for EmStat PEAK response.");
  return String(); // empty => error
}

void sendResultsAndDisplay(const String& peakA, const String& peakB) {
  // Build JSON or form payload
  String payload = "{\"peakA\":\"" + peakA + "\",\"peakB\":\"" + peakB + "\"}";
  displayStatus("Sending data...", payload.c_str(), nullptr);

  if (WiFi.status() == WL_CONNECTED) {
    HTTPClient http;
    http.begin(serverUrl);
    http.addHeader("Content-Type", "application/json");
    int httpCode = http.POST(payload);
    if (httpCode > 0) {
      String resp = http.getString();
      displayStatus("Diagnosis", resp.c_str(), nullptr);
      Serial.printf("Server response: %s\n", resp.c_str());
    } else {
      displayStatus("HTTP error", String(httpCode).c_str(), nullptr);
    }
    http.end();
  } else {
    displayStatus("No WiFi", "Cannot send", nullptr);
  }
}

void selectElectrode(int channel) {
  // Example: use a GPIO to drive an analog switch or use EmStat MUX16 and MethodSCRIPT mux_set_channel
  Serial.printf("Selecting electrode channel %d (implement hardware routing)\n", channel);
  delay(200);
}

bool startButtonPressed() {
  static unsigned long lastDebounce = 0;
  static bool lastState = HIGH;
  bool v = digitalRead(START_BUTTON_PIN);
  if (v == LOW && lastState == HIGH && millis() - lastDebounce > 200) {
    lastDebounce = millis();
    lastState = v;
    return true;
  }
  lastState = v;
  return false;
}

bool powerButtonPressed() {
  static unsigned long pressStart = 0;
  bool v = digitalRead(POWER_BUTTON_PIN) == LOW;
  if (v) {
    if (pressStart == 0) pressStart = millis();
    else if (millis() - pressStart > 500) { // 500 ms hold -> toggle
      pressStart = 0;
      return true;
    }
  } else {
    pressStart = 0;
  }
  return false;
}

void checkButtons() {
  if (powerButtonPressed()) {
    // toggle power
    deviceOn = !deviceOn;
    if (!deviceOn) {
      displayStatus("Powering off", nullptr, nullptr);
      delay(400);
    } else {
      displayStatus("Powering on", nullptr, nullptr);
      delay(400);
    }
  }
}
