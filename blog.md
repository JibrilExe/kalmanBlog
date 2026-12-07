# Kalman Filter Altimeter for Rockets: Barometer + Accelerometer Fusion in C

In November 2025 I was tasked with implementing the altitude estimation for AnTARES' first flight computer.
It was quite a journey, and with this post I hope to share my experience and knowledge with the world.

Back when I started on this project, I found sources like [*Discovery of the Kalman Filter as a Practical Tool for Aerospace and Industry*](https://ntrs.nasa.gov/citations/19860003843) by Leonard A. McGee and Stanley F. Schmidt (NASA, 1985), and many other demos. The paper, while an excellent and very detailed learning source, felt too meaty, and the other websites felt too vague and AI-generated.
My goal is to offer something in between: very technical, to the point, and aimed at anyone trying to implement an altimeter.


## Why Kalman and context:
The core strength of the filter is that it tries to model noise both from the sensors themselves and from the environment.
In general, you always use at least one physics model to predict the state and one measurement to correct it.

### Specific to our flight computer:
We chose to fuse the accelerometer and the barometer, so environmental noise could come from, for example, pressure anomalies or gusts of wind.
This set of sensors is enough: acceleration integrated to velocity serves as the physics model for the position, and the barometer reading converted to altitude serves as our measured altitude for correction.

For our altimeter, only one thing matters: how high am I? So we only need to know the position along the Z axis, which greatly reduces the dimension of our model and with it the risk of bugs and noise.
More specifically, we want to know this in the world frame, not in the rocket's body frame (that would translate to the number of meters traveled along the direction I was originally pointing).
Our internal state vector could look like this: [height, velocity, acceleration bias], explained in more detail below.


## Barometer to altitude conversion:
We chose a formula that calculates the average local sea level pressure based on the given altitude above sea level (ASL) and the ground temperature, and then uses it in the hope of getting a more accurate measured altitude.

From here on I will explain using snippets from our actual code, written for an STM32 chip.
All the initialization needs to do is measure the ground-level temperature and pressure, and use them together with the altitude ASL to calculate the local sea level pressure.

```C
// This code is run inside a freertos task and this is an extra guard to make sure pressure is valid before moving on.
while (sensorData.pressure < 50000.0f || sensorData.pressure > 150000.0f || sensorData.temp_baro < -50.0f || sensorData.temp_baro > 100.0f) {
    osDelay(100);
}

// Average pressure and temperature over calibration window
const int NUM_CALIB_SAMPLES = 20;
float total_pressure = 0.0f;
float total_temp = 0.0f;

for (int i = 0; i < NUM_CALIB_SAMPLES; i++) {
    osDelay(100);
    taskENTER_CRITICAL();
    total_pressure += sensorData.pressure;
    total_temp += sensorData.temp_baro;
    taskEXIT_CRITICAL();
}

float avg_ground_pressure = total_pressure / (float)NUM_CALIB_SAMPLES;
float avg_ground_temp_c = total_temp / (float)NUM_CALIB_SAMPLES;

groundTempC = avg_ground_temp_c;
seaLvlTempK = baro_calculate_sea_level_temp_k(groundTempC, GROUND_ELEVATION_M);
seaLvlPressure = baro_calculate_sea_level_pressure(avg_ground_pressure, groundTempC,
                                                    seaLvlTempK);
float baro_alt = baro_calculate_altitude(
    sensorData.pressure,
    seaLvlPressure,
    seaLvlTempK
);
init_kalman(baro_alt);
```

Our sea level temperature in Kelvin can be defined as the ground temperature in °C converted to Kelvin, plus the temperature change in Kelvin per meter times the given ASL.
This is the linear temperature lapse rate from the International Standard Atmosphere (ISA), with L = 0.0065 K/m in the troposphere.
```C
float celcius_to_kelvin(float temp_c){
    return temp_c + 273.15f;
}

float baro_calculate_sea_level_temp_k(float ground_temp_c, float ground_elevation_m)
{
    return celcius_to_kelvin(ground_temp_c) + BARO_LAPSE_RATE_K_PER_M * ground_elevation_m;
}
```

The sea level pressure follows from the barometric formula (with a constant lapse rate), used to reduce the measured pressure to sea level.
```C
float baro_calculate_sea_level_pressure(
    float ground_pressure_pa,
    float ground_temp_c,
    float sea_level_temp_k)
{
    float ground_temp_k = celcius_to_kelvin(ground_temp_c);

    return ground_pressure_pa *
           powf(sea_level_temp_k / ground_temp_k,
                (BARO_G * BARO_M) / (BARO_R * BARO_LAPSE_RATE_K_PER_M));
}
```

The altitude is the same barometric formula solved for height, also known as the pressure altitude formula.
```C
float baro_calculate_altitude(
    float pressure_pa,
    float sea_level_pressure_pa,
    float sea_level_temp_k)
{
    if (pressure_pa <= 0.0f ||
        sea_level_pressure_pa <= 0.0f)
    {
        return 0.0f;
    }

    return sea_level_temp_k / BARO_LAPSE_RATE_K_PER_M *
           (1.0f - powf(pressure_pa / sea_level_pressure_pa,
                        (BARO_R * BARO_LAPSE_RATE_K_PER_M) / (BARO_G * BARO_M)));
}
```

This is the standard barometric formula, but instead of the ISA standard-day values (101325 Pa, 15 °C) we use the sea-level pressure and temperature we derived from that day's measurements on the ground, giving us a model that is dynamically fitted to the environment.


## Acceleration to world frame:
Standard IMUs like the BNO055, used in our first design, do not deliver world-frame acceleration vectors, only body-frame ones. Luckily they can also deliver something called quaternions (quats), which are basically our rotation relative to the world frame, calculated from gyroscope, accelerometer and magnetometer values. If you want to learn more about quats: https://www.youtube.com/watch?v=zjMuIxRvygQ.

These quats can be used to rotate our raw acceleration into the world frame.
To rotate the measured vector **v** we use the orientation quaternion **q**:
$$v' = q \cdot v \cdot q^*$$

### Why we normalize first:
This formula is only a pure rotation when q has length 1. If it doesn't, the result is also scaled by |q|². Rounding errors can make the quaternion drift slowly away from length 1, as it can be updated thousands of times during a flight. We want to avoid propagating errors into our filter, as they can only grow.

```C
void rotate_vector_by_quat(
    float qw, float qx, float qy, float qz,
    float vx, float vy, float vz,
    float *rx, float *ry, float *rz
) {
    float norm_sq = qw * qw + qx * qx + qy * qy + qz * qz;
    if (norm_sq < 1.0e-6f) {
        // This is a sanity check, a norm close to 0 means nonsense rotation.
        *rx = vx;
        *ry = vy;
        *rz = vz;
        return;
    }

    float inv_norm = 1.0f / sqrtf(norm_sq);
    qw *= inv_norm;
    qx *= inv_norm;
    qy *= inv_norm;
    qz *= inv_norm;

    float ix =  qw * vx + qy * vz - qz * vy;
    float iy =  qw * vy + qz * vx - qx * vz;
    float iz =  qw * vz + qx * vy - qy * vx;
    float iw = -qx * vx - qy * vy - qz * vz;

    *rx = ix * qw - iw * qx - iy * qz + iz * qy;
    *ry = iy * qw - iw * qy - iz * qx + ix * qz;
    *rz = iz * qw - iw * qz - ix * qy + iy * qx;
}
```

## The actual filter

Our filter tracks three numbers: the previously mentioned state, consisting of altitude, velocity and bias.

Height and velocity are what we want to know. The bias is the constant offset of the accelerometer. If we ignored it, integrating it would make the height drift away.

### P, Q and R

A Kalman filter stores how sure it is about its estimate. For this it uses three covariance matrices:

**P**:
A 3 by 3 matrix (the state vector dimension) describing how certain we are about the current state. The diagonal holds the variance of each state component, and the other positions describe the covariance between two components. For example, P[0][1] is the covariance between height and velocity.

**Q**:
How much we distrust our motion model. It captures the noise created by the environment and the errors coming from our functions. We set it as three variables, Q_pos, Q_vel and Q_bias, and tuned them with actual flight data.

**R**:
The sensor noise, R_baro, also tuned with actual data (the first time with ground data only).

The key idea: predictions make P grow, and measurements reduce P. The balance between Q and R decides whom the filter trusts more. A large R means it mostly follows the accelerometer. A large Q means it mostly follows the barometer.

This can be seen as follows:
- Our barometer, the source of altitude, is very noisy (large R_baro)? → rely more on the accelerometer.
- Our estimates show a lot of variance, for example because the accelerometer is fooled by vibrations (large Q)? → rely more on the barometer.

### Step 1: Predict (accelerometer)
Acceleration is integrated to velocity and then used to get the altitude, corrected by the acceleration bias measured on the ground.

$$h = h + v\,\Delta t + \tfrac{1}{2} a\,\Delta t^2 \qquad v = v + a\,\Delta t \qquad b = b$$

Written as a matrix, for state-transition convenience:

$$F = \begin{bmatrix} 1 & \Delta t & -\tfrac{1}{2}\Delta t^2 \\ 0 & 1 & -\Delta t \\ 0 & 0 & 1 \end{bmatrix}$$

The uncertainty is updated with the covariance formula, and Q is added as the model's noise since the last update.

$$P = F P F^T + Q\,\Delta t$$

`kalman_predict_covariance` is this product written out by hand. P is symmetric, so we only compute the upper triangle and mirror it. Long time steps are split into sub-steps of at most 20 ms, and gaps longer than 250 ms are rejected as stale.

### Step 2: Update (barometer)

When a barometer reading comes in, we compare it with what the filter expected. The difference is the **innovation**:

$$y = h_{baro} - h$$

Next we compute how uncertain that difference is: the current variance of the altitude estimate plus the barometer noise.

$$S = P_{00} + R$$

From this follows the **Kalman gain**, one factor for each state:

$$K = \frac{1}{S}\begin{bmatrix} P_{00} \\ P_{10} \\ P_{20} \end{bmatrix}, \qquad x = x + K\,y$$

This reads as: update each state component by its covariance with the altitude, divided by how uncertain we are about our measured altitude. Here you see what we mentioned earlier: if the measured altitude noise is smaller than the uncertainty of our filter, K will be larger and the update will be bigger.

We also clamp the innovation to ±50 m, so a single bad barometer reading (for example a pressure spike during launch or ejection) doesn't mess up the filter too much.

### Updating P: the Joseph form

After an update, the uncertainty is reduced. The textbook formula is $P = (I - KH)P$, but in 32-bit floats we don't want to risk bugs from rounding errors, so we use the longer Joseph form instead:

$$P = (I - KH)\,P\,(I - KH)^T + K R K^T$$

Here $H = [1\ 0\ 0]$, because the barometer only measures height. This form always gives a valid (symmetric, positive semi-definite) covariance.

### Safety

After every predict and update, `kalman_state_is_finite()` checks that there are no NaNs, no infinities and no negative variances. If anything goes wrong, the filter marks itself unhealthy, and the deployment logic stops trusting its output.

```C
static KFParams normal_params = {0.05f, 0.8f, 0.1f, 2.0f}; // Defaults

// runtime params
static float Q_pos;
static float Q_vel;
static float Q_bias;
static float R_baro;

// Initial state uncertainty (big at start) FIXED for now, maybe change later if test flight..
static const float P_init_pos  = 100.0f;
static const float P_init_vel  =  25.0f;
static const float P_init_bias =   0.05f;
static const float max_baro_correction = 50.0f;
static const float max_prediction_step = 0.02f;
static const float max_prediction_interval = 0.25f;

// State and covariance
static float x[3] = {0.0f, 0.0f, 0.0f}; // [height, velocity, bias]
static float P[3][3] = {
    {P_init_pos, 0, 0},
    {0, P_init_vel, 0},
    {0, 0, P_init_bias}
};

static bool filter_initialized = false;
static bool filter_healthy = false;

static bool kalman_state_is_finite(void)
{
    for (int row = 0; row < 3; row++)
    {
        if (!isfinite(x[row]) || !isfinite(P[row][row]) || P[row][row] < 0.0f)
        {
            return false;
        }

        for (int column = 0; column < 3; column++)
        {
            if (!isfinite(P[row][column]))
            {
                return false;
            }
        }
    }

    return true;
}

void kalman_set_params(KFParams *params) {
    if (params == NULL ||
        !isfinite(params->Q_pos) || params->Q_pos < 0.0f ||
        !isfinite(params->Q_vel) || params->Q_vel < 0.0f ||
        !isfinite(params->Q_bias) || params->Q_bias < 0.0f ||
        !isfinite(params->R_baro) || params->R_baro <= 0.0f)
    {
        filter_healthy = false;
        return;
    }

    Q_pos  = params->Q_pos;
    Q_vel  = params->Q_vel;
    Q_bias = params->Q_bias;
    R_baro = params->R_baro;
}

void kalman_init(float initial_altitude, float initial_accel_bias) {
    Q_pos  = normal_params.Q_pos;
    Q_vel  = normal_params.Q_vel;
    Q_bias = normal_params.Q_bias;
    R_baro = normal_params.R_baro;
    x[0] = initial_altitude;   // start at pad altitude
    x[1] = 0.0f;
    x[2] = initial_accel_bias;               // initial accel bias guess = 0

    // reset covariance
    P[0][0] = P_init_pos; P[0][1] = P[0][2] = 0;
    P[1][0] = P[1][2] = 0; P[1][1] = P_init_vel;
    P[2][0] = P[2][1] = 0; P[2][2] = P_init_bias;

    filter_initialized = true;
    filter_healthy = isfinite(initial_altitude) &&
                     isfinite(initial_accel_bias) &&
                     kalman_state_is_finite();
}

static void kalman_predict_covariance(float dt)
{
    // Only read the required upper-triangle and diagonal elements
    float P00 = P[0][0], P01 = P[0][1], P02 = P[0][2];
    float P11 = P[1][1], P12 = P[1][2];
    float P22 = P[2][2];

    float dt2 = dt * dt;
    float dt3 = dt2 * dt;
    float dt4 = dt2 * dt2;

    P[0][0] = P00 + 2.0f*dt*P01 - dt2*P02 + dt2*P11 - dt3*P12 + 0.25f*dt4*P22 + Q_pos*dt;
    P[0][1] = P01 + dt*P11 - 0.5f*dt2*P12 - dt*P02 - dt2*P12 + 0.5f*dt3*P22;
    P[0][2] = P02 + dt*P12 - 0.5f*dt2*P22;

    P[1][0] = P[0][1];
    P[1][1] = P11 - 2.0f*dt*P12 + dt2*P22 + Q_vel*dt;
    P[1][2] = P12 - dt*P22;

    P[2][0] = P[0][2];
    P[2][1] = P[1][2];
    P[2][2] = P22 + Q_bias*dt;
}

bool kalman_update_baro(float baro_altitude)
{
    if (!filter_initialized || !filter_healthy || !isfinite(baro_altitude))
    {
        return false;
    }

    // Innovation
    float y = baro_altitude - x[0];

    // Limit max baro update
    if (y > max_baro_correction)
    {
        y = max_baro_correction;
    }
    else if (y < -max_baro_correction)
    {
        y = -max_baro_correction;
    }

    // Innovation covariance
    float S = P[0][0] + R_baro;

    if (!isfinite(S) || S <= 1.0e-6f)
    {
        filter_healthy = false;
        return false;
    }

    // Kalman gains
    float K0 = P[0][0] / S;
    float K1 = P[1][0] / S;
    float K2 = P[2][0] / S;

    // State update
    x[0] += K0 * y;
    x[1] += K1 * y;
    x[2] += K2 * y;

    // Joseph form keeps covariance positive semidefinite in float arithmetic.
    float P00 = P[0][0], P01 = P[0][1], P02 = P[0][2];
    float P11 = P[1][1], P12 = P[1][2], P22 = P[2][2];
    float innovation_variance = P00 + R_baro;
    float one_minus_K0 = 1.0f - K0;

    P[0][0] = one_minus_K0 * one_minus_K0 * P00 + K0 * K0 * R_baro;
    P[0][1] = one_minus_K0 * (P01 - K1 * P00) + K0 * K1 * R_baro;
    P[0][2] = one_minus_K0 * (P02 - K2 * P00) + K0 * K2 * R_baro;
    P[1][1] = P11 - 2.0f * K1 * P01 + K1 * K1 * innovation_variance;
    P[1][2] = P12 - K1 * P02 - K2 * P01 + K1 * K2 * innovation_variance;
    P[2][2] = P22 - 2.0f * K2 * P02 + K2 * K2 * innovation_variance;

    // Covariance symmetry
    P[1][0] = P[0][1];
    P[2][0] = P[0][2];
    P[2][1] = P[1][2];

    filter_healthy = kalman_state_is_finite();
    return filter_healthy;
}

bool kalman_predict(float accel_vertical,
                    float dt)
{
    if (!filter_initialized || !filter_healthy ||
        !isfinite(accel_vertical) || !isfinite(dt) ||
        dt <= 0.0f || dt > max_prediction_interval)
    {
        return false;
    }

    float a = accel_vertical - x[2];

    while (dt > 0.0f)
    {
        float step = fminf(dt, max_prediction_step);
        x[0] += x[1] * step + 0.5f * a * step * step;
        x[1] += a * step;
        kalman_predict_covariance(step);
        dt -= step;
    }

    filter_healthy = kalman_state_is_finite();
    return filter_healthy;
}

KFState kalman_get_state(void) {
    KFState state;
    state.height = x[0];
    state.velocity = x[1];
    state.accel_bias = x[2];
    state.timestamp = HAL_GetTick();
    state.valid = filter_initialized && filter_healthy;
    return state;
}

void kalman_apogee_reset(KFApogeeDetector *detector, const KFState *state)
{
    if (detector == NULL)
    {
        return;
    }

    bool state_is_valid = state != NULL &&
                          state->valid &&
                          isfinite(state->height) &&
                          isfinite(state->velocity);

    detector->peak_height = state_is_valid
        ? state->height
        : 0.0f;
    detector->last_sample_timestamp = state_is_valid ? state->timestamp : 0U;
    detector->confirmation_start_timestamp = 0U;
    detector->initialized = state_is_valid;
    detector->confirming = false;
    detector->triggered = false;
}

bool kalman_apogee_update(KFApogeeDetector *detector, const KFState *state)
{
    if (detector == NULL || state == NULL || detector->triggered)
    {
        return detector != NULL && detector->triggered;
    }

    if (!state->valid || !isfinite(state->height) || !isfinite(state->velocity) ||
        (state->timestamp - state->last_baro_timestamp) > KALMAN_APOGEE_MAX_BARO_AGE_MS)
    {
        detector->confirming = false;
        return false;
    }

    if (!detector->initialized)
    {
        kalman_apogee_reset(detector, state);
        return false;
    }

    if (state->timestamp == detector->last_sample_timestamp)
    {
        return false;
    }

    uint32_t sample_gap = state->timestamp - detector->last_sample_timestamp;
    detector->last_sample_timestamp = state->timestamp;
    if (sample_gap > KALMAN_APOGEE_MAX_SAMPLE_GAP_MS)
    {
        detector->confirming = false;
    }

    if (state->height > detector->peak_height)
    {
        detector->peak_height = state->height;
        detector->confirming = false;
        return false;
    }

    bool altitude_dropped =
        (detector->peak_height - state->height) >= KALMAN_APOGEE_MIN_DROP_M;
    bool velocity_falling =
        state->velocity <= KALMAN_APOGEE_MAX_VELOCITY_MPS;

    if (!altitude_dropped || !velocity_falling)
    {
        detector->confirming = false;
        return false;
    }

    if (!detector->confirming)
    {
        detector->confirmation_start_timestamp = state->timestamp;
        detector->confirming = true;
        return false;
    }

    if ((state->timestamp - detector->confirmation_start_timestamp) >=
        KALMAN_APOGEE_CONFIRMATION_MS)
    {
        detector->triggered = true;
    }

    return detector->triggered;
}

bool kalman_main_update(KFMainDetector *detector, const KFState *state,
                        float deploy_height, uint32_t now_ms)
{
    if (detector == NULL || state == NULL || detector->triggered)
    {
        return detector != NULL && detector->triggered;
    }

    if (!state->valid || !isfinite(state->height) || !isfinite(state->velocity) ||
        !isfinite(deploy_height) ||
        (now_ms - state->timestamp) > KALMAN_APOGEE_MAX_SAMPLE_GAP_MS ||
        (state->timestamp - state->last_baro_timestamp) > KALMAN_APOGEE_MAX_BARO_AGE_MS)
    {
        detector->confirming = false;
        return false;
    }

    if (detector->initialized && state->timestamp == detector->last_sample_timestamp)
    {
        return false;
    }

    if (!detector->initialized ||
        (state->timestamp - detector->last_sample_timestamp) > KALMAN_APOGEE_MAX_SAMPLE_GAP_MS)
    {
        detector->confirming = false;
    }
    detector->initialized = true;
    detector->last_sample_timestamp = state->timestamp;

    if (state->height >= deploy_height || state->velocity >= 0.0f)
    {
        detector->confirming = false;
        return false;
    }

    if (!detector->confirming)
    {
        detector->confirmation_start_timestamp = state->timestamp;
        detector->confirming = true;
        return false;
    }

    detector->triggered = (state->timestamp - detector->confirmation_start_timestamp) >=
                          KALMAN_MAIN_CONFIRMATION_MS;
    return detector->triggered;
}
```

If you actually read the code, you'll notice that there is also an apogee detector included. It's actually quite simple: if both our velocity and altitude tell us that we are falling for a set time window, we detect apogee. If we ever detect that we are not falling within that window, it resets.


### Bonus: the higher-level API that calls the lower-level filter code

It might look like a lot, but it's actually just:
- Sanity-check the sensor values
- Call the estimator with the acceleration
- Update with the barometer
```C
#define BARO_LAPSE_RATE_K_PER_M 0.0065f
#define BARO_R 8.314462618f
#define BARO_M 0.0289644f
#define BARO_G 9.80665f

/* ---------- Nominal parameters ---------- */
static KFParams params_nominal = {
    .Q_pos  = 0.08f,
    .Q_vel  = 0.6f,
    .Q_bias = 0.0002f,
    .R_baro = 1.2f
};

void init_kalman(float initial_altitude)
{
    float accel, accel_2, accel_3;
	SensorData sample;
	taskENTER_CRITICAL();
	sample = sensorData;
	taskEXIT_CRITICAL();

    rotate_vector_by_quat(sample.qw, sample.qx, sample.qy, sample.qz,
                          sample.acc_x, sample.acc_y, sample.acc_z,
                          &accel_2, &accel_3, &accel);

    float q_norm_sq = sample.qw * sample.qw +
                      sample.qx * sample.qx +
                      sample.qy * sample.qy +
                      sample.qz * sample.qz;
    float initial_bias = accel - 9.80665f;
    if (!isfinite(q_norm_sq) || q_norm_sq < 0.8f || q_norm_sq > 1.2f ||
        !isfinite(initial_bias) || fabsf(initial_bias) > 2.0f)
    {
        initial_bias = 0.0f;
    }

    kalman_init(initial_altitude, initial_bias);
    kalman_set_params(&params_nominal);

    currentState = kalman_get_state();
    currentState.timestamp = sample.timestamp;
    currentState.last_baro_timestamp = sample.timestamp;
    last_time_ms = sample.timestamp;
    last_baro_update_ms = sample.timestamp;
}

/* run one KF step */
KFState kalmanStep(void)
{
    float accel, accel_2, accel_3;
	SensorData sample;
	taskENTER_CRITICAL();
	sample = sensorData;
	taskEXIT_CRITICAL();

	if (sample.timestamp == last_time_ms)
	{
		return currentState;
	}

    rotate_vector_by_quat(sample.qw, sample.qx, sample.qy, sample.qz,
                          sample.acc_x, sample.acc_y, sample.acc_z,
                          &accel_2, &accel_3, &accel);

    float dt = (float)(sample.timestamp - last_time_ms) / 1000.0f;
    last_time_ms = sample.timestamp;

    bool baro_valid = isfinite(sample.pressure) &&
                      sample.pressure >= 10000.0f &&
                      sample.pressure <= 120000.0f &&
                      isfinite(sample.temp_baro) &&
                      sample.temp_baro >= -50.0f &&
                      sample.temp_baro <= 100.0f &&
                      isfinite(seaLvlPressure) &&
                      seaLvlPressure > 0.0f;

    float q_norm_sq = sample.qw * sample.qw +
                      sample.qx * sample.qx +
                      sample.qy * sample.qy +
                      sample.qz * sample.qz;
    bool accel_valid = isfinite(sample.acc_x) &&
                       isfinite(sample.acc_y) &&
                       isfinite(sample.acc_z) &&
                       isfinite(q_norm_sq) &&
                       q_norm_sq >= 0.8f &&
                       q_norm_sq <= 1.2f;

    float kinematic_accel = accel_valid
        ? accel - 9.80665f
        : currentState.accel_bias;
    bool prediction_valid = kalman_predict(kinematic_accel, dt);

    float baro_alt = NAN;
    if (baro_valid)
    {
        baro_alt = baro_calculate_altitude(
            sample.pressure,
            seaLvlPressure,
            seaLvlTempK
        );
        if (kalman_update_baro(baro_alt))
        {
            last_baro_update_ms = sample.timestamp;
        }
    }

    currentState = kalman_get_state();
    currentState.timestamp = sample.timestamp;
    currentState.last_baro_timestamp = last_baro_update_ms;
    currentState.valid = currentState.valid &&
                         prediction_valid &&
                         (sample.timestamp - last_baro_update_ms) <=
                             KALMAN_APOGEE_MAX_BARO_AGE_MS;
    return currentState;
}
```



## Lessons learned:

Add safeguards like the innovation check on the barometer, and log when they are hit.

Barometer spikes during launch, and especially when passing Mach 1, are a thing.

You are limited by your sensors. Our first IMU, the BNO055, has an acceleration cap of 4g in fusion mode, and we did use fusion mode to get quaternions calculated by the IMU itself. This means that during our second launch our measured acceleration capped at 4g while the vehicle reached Mach 1. How would this affect the filter? In theory it should stop trusting the accelerometer and put all its faith in the barometer. To make this more effective, we could extend our current code with dynamic Q values.

Limiting the innovation during shocks is one option, but simply ignoring the barometer and accelerometer during events like chute deployment is also a valid option.

Aerospace code needs safeguards upon safeguards upon safeguards: quaternion normalization, ... What will you do if the uncertainty grows too much? Do you still trust the detector? What is your backup?

Don't rely on telemetry alone for data: have onboard flash or an SD card, and try to make them survive a crash.

Why not use GPS as external validation? It simply updated too slowly in our tests and would add more complexity and risk of bugs, but it could be tested as a lower-rate measurement update in a later version.

## Next steps:

Update R_baro and Q values dynamically.

Build a test chamber to simulate an actual flight without flying, by lowering the pressure and applying acceleration to see how the sensors behave.

Read up on actual space code standards and try to conform to them.

## Validation

Here I present the only decent logs I have: during both flights in AnTARES rockets, either the onboard data was missing or the telemetry was insufficient. So I developed my own variant on an ESP32 and flew it in a baby rocket.

In the plot you can see that launch was detected very late, because I set the launch acceleration threshold too high. You can also see that the pyro was fired before apogee detection: I fired it manually because I didn't trust it enough yet and just wanted data. The code actually did detect apogee right after the spike, which gives me confidence that it would have worked.

You can see how the barometer and accelerometer throw off the Kalman filter by about 10 meters, but also how it recovers after the spike, which gives me confidence that the covariance model worked.

![Baby rocket flight](image.png)

I'd love to have logs like these from a higher-power rocket launch :)

## The end

You don't have to thrust my code, there are many examples out there if you know where to look, for example the CATS Vega codebase:
https://github.com/catsystems/cats-embedded


