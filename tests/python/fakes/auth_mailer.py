"""Stand-in for gear.mailer that writes the message to stderr instead of sending it."""

import sys


def send_email(recipients, subject, text, html=None):
    print(recipients, subject, text, html, sep="\n", file=sys.stderr)
