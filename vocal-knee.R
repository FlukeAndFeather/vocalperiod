library(tidyverse)

# Read data
tag_derived <- read_csv("data/MarEcoTel_SMRT_Dataset99.csv")
pam_derived <- read_csv("data/VocalPeriod_GooseBeaked_Oregon.csv") |> 
  mutate(across(c(`End time`, `Start time`), lubridate::mdy_hms),
         click_dur_sec = as.numeric(`End time` - `Start time`, unit = "secs")) |> 
  filter(click_dur_sec >= 5 * 60)

rotate_cw <- function(x, y, theta) {
  tibble(
    x = x * cos(theta) + y * sin(theta),
    y = -x * sin(theta) + y * cos(theta)
  )
}

# With tag
tag_angle <- atan2(1, max(tag_derived$click_dur_sec) - min(tag_derived$click_dur_sec))
tag_rot <- rotate_cw(sort(tag_derived$click_dur_sec) - min(tag_derived$click_dur_sec),
                     seq(0, 1, length.out = nrow(tag_derived)),
                     tag_angle)
tag_rot$x <- sort(tag_derived$click_dur_sec)
tag_knee <- c(tag_rot$x[which.max(tag_rot$y)],
              seq(0, 1, length.out = nrow(tag_derived))[[which.max(tag_rot$y)]])

plot(sort(tag_derived$click_dur_sec),
     seq(0, 1, length.out = nrow(tag_derived)))
segments(min(tag_derived$click_dur_sec), 0, max(tag_derived$click_dur_sec), 1,
         col = "red")
abline(v = tag_knee[1], col = "blue")
plot(tag_rot)
segments(0, 0, max(tag_rot$x), 0,
         col = "red")
abline(v = tag_knee[1], col = "blue")
title(sprintf("Knee = (%0.2f, %0f)", tag_knee[1], tag_knee[2]))

# With pam
pam_angle <- atan2(1, max(pam_derived$click_dur_sec) - min(pam_derived$click_dur_sec))
pam_rot <- rotate_cw(sort(pam_derived$click_dur_sec) - min(pam_derived$click_dur_sec),
                     seq(0, 1, length.out = nrow(pam_derived)),
                     pam_angle)
pam_rot$x <- sort(pam_derived$click_dur_sec)
pam_knee <- c(pam_rot$x[which.max(pam_rot$y)],
              seq(0, 1, length.out = nrow(pam_derived))[[which.max(pam_rot$y)]])

plot(sort(pam_derived$click_dur_sec),
     seq(0, 1, length.out = nrow(pam_derived)))
segments(min(pam_derived$click_dur_sec), 0, max(pam_derived$click_dur_sec), 1,
         col = "red")
abline(v = pam_knee[1], col = "blue")
plot(pam_rot)
segments(0, 0, max(pam_rot$x), 0,
         col = "red")
abline(v = pam_knee[1], col = "blue")
title(sprintf("Knee = (%0.2f, %0f)", pam_knee[1], pam_knee[2]))

