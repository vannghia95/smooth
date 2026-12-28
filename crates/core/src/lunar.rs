//! Vietnamese lunisolar dates, using the UTC+7 calendar, not the Chinese UTC+8 calendar.
//! Adapted from FelixTNG/vn-lunar-calendar (MIT), based on Hồ Ngọc Đức's
//! published astronomical approximation: https://xemamlich.uhm.vn/calrules.html.
//! Supported Gregorian dates: 1900-01-01 through 2100-12-31.
//! Dates close to astronomical midnight may differ from high-precision official almanacs.

use crate::date::Date;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LunarDate {
    pub year: i32,
    pub month: u8,
    pub day: u8,
    pub leap: bool,
}

impl LunarDate {
    /// Compact calendar-cell date; '*' marks a leap month.
    pub fn short(self) -> String {
        format!("{}/{}{}", self.day, self.month, if self.leap { "*" } else { "" })
    }

    pub fn is_observance(self) -> bool {
        matches!(self.day, 1 | 15)
    }

    /// Sexagenary year name in Vietnamese.
    pub fn can_chi(self) -> String {
        const STEMS: [&str; 10] = ["Giáp", "Ất", "Bính", "Đinh", "Mậu", "Kỷ", "Canh", "Tân", "Nhâm", "Quý"];
        const BRANCHES: [&str; 12] = ["Tý", "Sửu", "Dần", "Mão", "Thìn", "Tỵ", "Ngọ", "Mùi", "Thân", "Dậu", "Tuất", "Hợi"];
        format!("{} {}", STEMS[(self.year + 6).rem_euclid(10) as usize], BRANCHES[(self.year + 8).rem_euclid(12) as usize])
    }
}

// Original conversion routines:
// MIT License
//
// Copyright (c) 2026 Felix
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

/// Vietnam Standard Time offset used by the official civil calendar.
pub const VN_TZ: f64 = 7.0;

const SYNODIC_MONTH: f64 = 29.530588853;
const NEW_MOON_EPOCH: f64 = 2_415_021.076_998_695;

fn floor_i(x: f64) -> i32 {
    x.floor() as i32
}

/// Gregorian civil day number; Smooth's epoch is 1970-01-01.
fn jd_from_date(day: u8, month: u8, year: i32) -> i32 {
    (Date::new(year, month, day).days() + 2_440_588) as i32
}

fn new_moon(k: i32) -> f64 {
    let k = f64::from(k);
    let t = k / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let dr = std::f64::consts::PI / 180.0;
    let mut jd1 = 2_415_020.759_33 + 29.530_588_68 * k + 0.000_117_8 * t2 - 0.000_000_155 * t3;
    jd1 += 0.000_33 * ((166.56 + 132.87 * t - 0.009_173 * t2) * dr).sin();
    let m = 359.2242 + 29.105_356_08 * k - 0.000_033_3 * t2 - 0.000_003_47 * t3;
    let mpr = 306.0253 + 385.816_918_06 * k + 0.010_730_6 * t2 + 0.000_012_36 * t3;
    let f = 21.2964 + 390.670_506_46 * k - 0.001_652_8 * t2 - 0.000_002_39 * t3;
    let mut c1 = (0.1734 - 0.000_393 * t) * (m * dr).sin() + 0.0021 * (2.0 * dr * m).sin();
    c1 = c1 - 0.4068 * (mpr * dr).sin() + 0.0161 * (dr * 2.0 * mpr).sin();
    c1 -= 0.0004 * (dr * 3.0 * mpr).sin();
    c1 = c1 + 0.0104 * (dr * 2.0 * f).sin() - 0.0051 * (dr * (m + mpr)).sin();
    c1 = c1 - 0.0074 * (dr * (m - mpr)).sin() + 0.0004 * (dr * (2.0 * f + m)).sin();
    c1 = c1 - 0.0004 * (dr * (2.0 * f - m)).sin() - 0.0006 * (dr * (2.0 * f + mpr)).sin();
    c1 = c1 + 0.0010 * (dr * (2.0 * f - mpr)).sin() + 0.0005 * (dr * (2.0 * mpr + m)).sin();
    let deltat = if t < -11.0 { 0.001 + 0.000_839 * t + 0.000_226_1 * t2 - 0.000_008_45 * t3 - 0.000_000_081 * t * t3 } else { -0.000_278 + 0.000_265 * t + 0.000_262 * t2 };
    jd1 + c1 - deltat
}

fn new_moon_day(k: i32, time_zone: f64) -> i32 {
    floor_i(new_moon(k) + 0.5 + time_zone / 24.0)
}

/// Sun true longitude in radians, range `[0, 2π)`.
fn sun_longitude_rad(jdn: f64) -> f64 {
    let t = (jdn - 2_451_545.0) / 36525.0;
    let t2 = t * t;
    let dr = std::f64::consts::PI / 180.0;
    let m = 357.52910 + 35999.05030 * t - 0.000_155_9 * t2 - 0.000_000_48 * t * t2;
    let l0 = 280.46645 + 36000.76983 * t + 0.000_303_2 * t2;
    let mut dl = (1.914600 - 0.004_817 * t - 0.000_014 * t2) * (dr * m).sin();
    dl += (0.019_993 - 0.000_101 * t) * (dr * 2.0 * m).sin() + 0.000_290 * (dr * 3.0 * m).sin();
    let mut l = (l0 + dl) * dr;
    l -= std::f64::consts::PI * 2.0 * (l / (std::f64::consts::PI * 2.0)).floor();
    l
}

/// Major solar-term index 0..=11 (0 = Xuân Phân, 9 = Đông Chí).
fn major_term_index(day_number: i32, time_zone: f64) -> i32 {
    // `/ π * 6` maps `[0, 2π)` onto `[0, 12)` so Đông Chí (270°) is 9.
    floor_i(sun_longitude_rad(f64::from(day_number) - 0.5 - time_zone / 24.0) / std::f64::consts::PI * 6.0)
}

fn lunar_month_11(year: i32, time_zone: f64) -> i32 {
    let off = f64::from(jd_from_date(31, 12, year) - 2_415_021);
    let k = floor_i(off / SYNODIC_MONTH);
    let nm = new_moon_day(k, time_zone);
    if major_term_index(nm, time_zone) >= 9 {
        new_moon_day(k - 1, time_zone)
    } else {
        nm
    }
}

fn leap_month_offset(a11: i32, time_zone: f64) -> i32 {
    let k = floor_i(0.5 + (f64::from(a11) - NEW_MOON_EPOCH) / SYNODIC_MONTH);
    let mut i = 1;
    let mut arc = major_term_index(new_moon_day(k + i, time_zone), time_zone);
    loop {
        let last = arc;
        i += 1;
        arc = major_term_index(new_moon_day(k + i, time_zone), time_zone);
        if arc == last || i >= 14 {
            break;
        }
    }
    i - 1
}

/// Convert a Gregorian date (Vietnam civil day) to a lunar date.
pub fn solar_to_lunar(date: Date) -> Option<LunarDate> {
    let Date { y: year, m: month, d: day } = date;
    if !(1900..=2100).contains(&year) || !(1..=12).contains(&month) || day == 0 || day > date.month_len() {
        return None;
    }
    let time_zone = VN_TZ;
    let day_number = jd_from_date(day, month, year);
    let mut k = floor_i((f64::from(day_number) - NEW_MOON_EPOCH) / SYNODIC_MONTH);
    // The mean synodic month is only an estimate. At civil midnight it can
    // select the next lunation; bracket the actual new-moon day on both sides.
    while new_moon_day(k, time_zone) > day_number {
        k -= 1;
    }
    while new_moon_day(k + 1, time_zone) <= day_number {
        k += 1;
    }
    let month_start = new_moon_day(k, time_zone);
    let mut a11 = lunar_month_11(year, time_zone);
    let mut b11 = a11;
    let mut lunar_year = if a11 >= month_start {
        a11 = lunar_month_11(year - 1, time_zone);
        year
    } else {
        b11 = lunar_month_11(year + 1, time_zone);
        year + 1
    };
    let lunar_day = day_number - month_start + 1;
    let diff = floor_i(f64::from(month_start - a11) / 29.0);
    let mut lunar_leap = false;
    let mut lunar_month = diff + 11;
    if b11 - a11 > 365 {
        let leap_diff = leap_month_offset(a11, time_zone);
        if diff >= leap_diff {
            lunar_month = diff + 10;
            if diff == leap_diff {
                lunar_leap = true;
            }
        }
    }
    if lunar_month > 12 {
        lunar_month -= 12;
    }
    if lunar_month >= 11 && diff < 4 {
        lunar_year -= 1;
    }
    if !(1..=30).contains(&lunar_day) || !(1..=12).contains(&lunar_month) {
        return None;
    }
    Some(LunarDate { year: lunar_year, month: lunar_month as u8, day: lunar_day as u8, leap: lunar_leap })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(y: i32, m: u8, d: u8, expected: (i32, u8, u8, bool)) {
        let l = solar_to_lunar(Date::new(y, m, d)).unwrap();
        assert_eq!((l.year, l.month, l.day, l.leap), expected);
    }

    #[test]
    fn vietnamese_calendar_reference_dates() {
        check(2007, 2, 17, (2007, 1, 1, false)); // differs from China
        check(2024, 2, 10, (2024, 1, 1, false));
        check(2025, 1, 29, (2025, 1, 1, false));
        check(2025, 7, 25, (2025, 6, 1, true));
        check(2025, 8, 23, (2025, 7, 1, false));
        check(2026, 2, 16, (2025, 12, 29, false));
        check(2026, 2, 17, (2026, 1, 1, false));
        check(2026, 3, 3, (2026, 1, 15, false));
        check(2027, 2, 6, (2027, 1, 1, false));
        check(2026, 12, 28, (2026, 11, 20, false));
        assert_eq!(solar_to_lunar(Date::new(2026, 2, 17)).unwrap().can_chi(), "Bính Ngọ");
    }

    #[test]
    fn display_labels_and_observances() {
        let leap = solar_to_lunar(Date::new(2025, 7, 25)).unwrap();
        assert_eq!(leap.short(), "1/6*");
        assert!(leap.is_observance());
        let full = solar_to_lunar(Date::new(2026, 3, 3)).unwrap();
        assert_eq!(full.short(), "15/1");
        assert!(full.is_observance());
        let ordinary = solar_to_lunar(Date::new(2026, 12, 28)).unwrap();
        assert_eq!(ordinary.short(), "20/11");
        assert!(!ordinary.is_observance());
    }

    #[test]
    fn boundaries_and_month_lengths() {
        assert!(solar_to_lunar(Date::new(1899, 12, 31)).is_none());
        assert!(solar_to_lunar(Date::new(2101, 1, 1)).is_none());
        assert!(solar_to_lunar(Date::new(2026, 2, 30)).is_none());
        let first = Date::new(1900, 1, 1).days();
        let last = Date::new(2100, 12, 31).days();
        let mut previous = solar_to_lunar(Date::from_days(first)).unwrap();
        for day in first + 1..=last {
            let l = solar_to_lunar(Date::from_days(day)).unwrap();
            if l.day == 1 {
                assert!(matches!(previous.day, 29 | 30));
            } else {
                assert_eq!(l.day, previous.day + 1);
                assert_eq!((l.year, l.month, l.leap), (previous.year, previous.month, previous.leap));
            }
            previous = l;
        }
    }
}
