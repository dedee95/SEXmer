//! Pure-Rust high-DPI RGBA rasterizer, 2D Gaussian smooth density, and PNG/Base64 data-URI encoder.

use png::{BitDepth, ColorType, Compression, Encoder};

/// Premultiplied-style RGBA8 pixel buffer (transparent background by default).
pub struct RgbaCanvas {
    pub width: usize,
    pub height: usize,
    pub pixels: Vec<u8>, // RGBA, length = width * height * 4
}

impl RgbaCanvas {
    pub fn new_transparent(width: usize, height: usize) -> Self {
        Self {
            width,
            height,
            pixels: vec![0u8; width * height * 4],
        }
    }

    pub fn new_white(width: usize, height: usize) -> Self {
        Self {
            width,
            height,
            pixels: vec![255u8; width * height * 4],
        }
    }

    /// Alpha-composite a single pixel `(r, g, b)` with coverage alpha `a` in `0.0..=1.0`.
    #[inline(always)]
    pub fn blend_pixel(&mut self, x: usize, y: usize, r: u8, g: u8, b: u8, a: f32) {
        if x >= self.width || y >= self.height || a <= 0.001 {
            return;
        }
        let idx = (y * self.width + x) * 4;
        let sa = a.clamp(0.0, 1.0);
        let da = self.pixels[idx + 3] as f32 / 255.0;
        let out_a = sa + da * (1.0 - sa);
        if out_a <= 1e-6 {
            return;
        }
        let sr = r as f32;
        let sg = g as f32;
        let sb = b as f32;
        let dr = self.pixels[idx] as f32;
        let dg = self.pixels[idx + 1] as f32;
        let db = self.pixels[idx + 2] as f32;
        let inv = 1.0 / out_a;
        self.pixels[idx] = ((sr * sa + dr * da * (1.0 - sa)) * inv).round().clamp(0.0, 255.0) as u8;
        self.pixels[idx + 1] = ((sg * sa + dg * da * (1.0 - sa)) * inv).round().clamp(0.0, 255.0) as u8;
        self.pixels[idx + 2] = ((sb * sa + db * da * (1.0 - sa)) * inv).round().clamp(0.0, 255.0) as u8;
        self.pixels[idx + 3] = (out_a * 255.0).round().clamp(0.0, 255.0) as u8;
    }

    /// Draw an antialiased filled disc centered at `(cx, cy)` with radius `rad_px`.
    #[inline]
    pub fn draw_disc(&mut self, cx: f64, cy: f64, rad_px: f64, rgb: (u8, u8, u8), alpha: f32) {
        let min_x = (cx - rad_px - 1.0).floor().max(0.0) as usize;
        let max_x = ((cx + rad_px + 1.0).ceil() as usize).min(self.width.saturating_sub(1));
        let min_y = (cy - rad_px - 1.0).floor().max(0.0) as usize;
        let max_y = ((cy + rad_px + 1.0).ceil() as usize).min(self.height.saturating_sub(1));
        if min_x > max_x || min_y > max_y {
            return;
        }
        let r_outer = rad_px + 0.5;
        let r_outer_sq = r_outer * r_outer;
        let r_inner = (rad_px - 0.5).max(0.0);
        let r_inner_sq = r_inner * r_inner;

        for py in min_y..=max_y {
            let dy = (py as f64 + 0.5) - cy;
            let dy2 = dy * dy;
            for px in min_x..=max_x {
                let dx = (px as f64 + 0.5) - cx;
                let d2 = dx * dx + dy2;
                if d2 >= r_outer_sq {
                    continue;
                }
                let cov = if d2 <= r_inner_sq {
                    1.0f32
                } else {
                    (r_outer - d2.sqrt()).clamp(0.0, 1.0) as f32
                };
                self.blend_pixel(px, py, rgb.0, rgb.1, rgb.2, alpha * cov);
            }
        }
    }

    /// Encode this canvas as an in-memory PNG and return a Base64 data URI string.
    pub fn to_png_data_uri(&self) -> Result<String, String> {
        let mut png_bytes = Vec::with_capacity(self.width * self.height / 4);
        {
            let mut enc = Encoder::new(&mut png_bytes, self.width as u32, self.height as u32);
            enc.set_color(ColorType::Rgba);
            enc.set_depth(BitDepth::Eight);
            enc.set_compression(Compression::Fast);
            let mut writer = enc
                .write_header()
                .map_err(|e| format!("PNG header error: {}", e))?;
            writer
                .write_image_data(&self.pixels)
                .map_err(|e| format!("PNG write error: {}", e))?;
        }
        Ok(format!("data:image/png;base64,{}", base64_encode(&png_bytes)))
    }
}

/// Separable 2D Gaussian blur (`sigma` in grid cells) matching `scipy.ndimage.gaussian_filter`.
pub fn gaussian_blur_2d(grid: &[f64], w: usize, h: usize, sigma: f64) -> Vec<f64> {
    let radius = (4.0 * sigma).ceil() as isize;
    let klen = (2 * radius + 1) as usize;
    let mut kernel = vec![0.0f64; klen];
    let mut sum = 0.0f64;
    for i in -radius..=radius {
        let v = (-(i * i) as f64 / (2.0 * sigma * sigma)).exp();
        kernel[(i + radius) as usize] = v;
        sum += v;
    }
    for v in &mut kernel {
        *v /= sum;
    }

    // Horizontal pass
    let mut tmp = vec![0.0f64; w * h];
    for y in 0..h {
        let row = y * w;
        for x in 0..w {
            let mut acc = 0.0;
            for k in -radius..=radius {
                let sx = (x as isize + k).clamp(0, (w - 1) as isize) as usize;
                acc += grid[row + sx] * kernel[(k + radius) as usize];
            }
            tmp[row + x] = acc;
        }
    }

    // Vertical pass
    let mut out = vec![0.0f64; w * h];
    for y in 0..h {
        for x in 0..w {
            let mut acc = 0.0;
            for k in -radius..=radius {
                let sy = (y as isize + k).clamp(0, (h - 1) as isize) as usize;
                acc += tmp[sy * w + x] * kernel[(k + radius) as usize];
            }
            out[y * w + x] = acc;
        }
    }
    out
}

/// Matplotlib-style `Blues` colormap starting cleanly from pure `#FFFFFF` at `t = 0`.
pub fn blues_colormap(t: f64) -> (u8, u8, u8) {
    if t <= 1e-6 {
        return (255, 255, 255);
    }
    // Stops matching Matplotlib Blues(0.15..1.0)
    const STOPS: [(f64, [f64; 3]); 7] = [
        (0.00, [255.0, 255.0, 255.0]),
        (0.02, [224.0, 236.0, 247.0]),
        (0.20, [189.0, 215.0, 231.0]),
        (0.40, [130.0, 186.0, 219.0]),
        (0.60, [66.0, 146.0, 198.0]),
        (0.80, [24.0, 100.0, 170.0]),
        (1.00, [8.0, 48.0, 107.0]),
    ];
    let x = t.clamp(0.0, 1.0);
    for w in STOPS.windows(2) {
        if x <= w[1].0 {
            let f = ((x - w[0].0) / (w[1].0 - w[0].0)).clamp(0.0, 1.0);
            let r = w[0].1[0] + f * (w[1].1[0] - w[0].1[0]);
            let g = w[0].1[1] + f * (w[1].1[1] - w[0].1[1]);
            let b = w[0].1[2] + f * (w[1].1[2] - w[0].1[2]);
            return (r.round() as u8, g.round() as u8, b.round() as u8);
        }
    }
    (8, 48, 107)
}

/// Zero-dependency RFC 4648 Base64 encoder.
pub fn base64_encode(input: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(input.len().div_ceil(3) * 4);
    let (chunks, rem) = input.as_chunks::<3>();
    for c in chunks {
        let n = ((c[0] as u32) << 16) | ((c[1] as u32) << 8) | (c[2] as u32);
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push(TABLE[((n >> 6) & 63) as usize] as char);
        out.push(TABLE[(n & 63) as usize] as char);
    }
    if rem.len() == 1 {
        let n = (rem[0] as u32) << 16;
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push('=');
        out.push('=');
    } else if rem.len() == 2 {
        let n = ((rem[0] as u32) << 16) | ((rem[1] as u32) << 8);
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push(TABLE[((n >> 6) & 63) as usize] as char);
        out.push('=');
    }
    out
}
