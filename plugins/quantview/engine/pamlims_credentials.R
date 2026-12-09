# Copied from the DPDP pipeline (Claude_Shiny/tools/pamlims_credentials.R). Save this account's PAMLIMS login; QuantView's `lims`
# command reads the order's sample list with it. Run it yourself in a terminal (it asks for the password without showing it):
#   python3 -m quantview lims-login
# Writes $QUANTVIEW_PAMLIMS_CREDENTIALS / $DPDP_PAMLIMS_CREDENTIALS (default ~/.pamlims_credentials.rds, shared with DPDP), readable by this account only (mode 600).
# The app's own file (PAMLIMS_LOGIN_PATH in /etc/R/Renviron) is not touched.

path <- Sys.getenv("QUANTVIEW_PAMLIMS_CREDENTIALS", Sys.getenv("DPDP_PAMLIMS_CREDENTIALS", file.path(Sys.getenv("HOME"), ".pamlims_credentials.rds")))
cat("PAMLIMS login for QuantView (and the DPDP pipeline)\nSaved to:", path, "\n\n")
# Read from the terminal itself (askpass does not prompt under Rscript); the password is typed with echo off.
tty <- file("/dev/tty", "r")
ask <- function(prompt, hide = FALSE) {
  cat(prompt); flush(stdout())
  if (hide) { system("stty -echo < /dev/tty"); on.exit({ system("stty echo < /dev/tty"); cat("\n") }) }
  readLines(tty, n = 1)
}
email <- trimws(ask("PAMLIMS email: "))
password <- ask("PAMLIMS password (not shown): ", hide = TRUE)
close(tty)
if (!nzchar(email) || is.null(password) || !nzchar(password)) stop("Email and password are both needed; nothing saved.")
old <- Sys.umask("077")                       # the file is created private, not made private afterwards
saveRDS(list(email = email, password = password), path)
Sys.umask(old); Sys.chmod(path, "600")
cat("\nSaved for", email, "(", nchar(password), "characters ). Only this account can read", path, "\n")
