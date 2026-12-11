"""
mailer.py - Sending e-mail from gEAR.

Uses the account in gear.ini [email_sender] (address, password, and optionally smtp_server,
default smtp.gmail.com:587). Curator notifications go to the comma-separated addresses in
gear.ini [curation] notify_emails.
"""

import smtplib
import sys
from email.mime.multipart import MIMEMultipart
from email.mime.text import MIMEText

from gear.serverconfig import ServerConfig

DEFAULT_SMTP_SERVER = "smtp.gmail.com:587"

# Added to login failures. Gmail closes the connection without a reply when it refuses a login,
# so smtplib's own message ("Connection unexpectedly closed") does not point at the credentials.
LOGIN_FAILURE_HINT = (
    "check [email_sender] address and password in gear.ini. Gmail needs an app password, and"
    " revokes it when the account password changes or 2-Step Verification is turned off"
)


class MailerError(Exception):
    """An e-mail could not be sent. The message names the SMTP step that failed."""


def send_email(recipients: list[str], subject: str, text: str, html: str | None = None) -> None:
    """
    Send an e-mail with a plain text body and, optionally, an HTML alternative.

    Raises KeyError if gear.ini has no [email_sender] address or password, and MailerError
    if delivery fails.
    """
    config = ServerConfig().parse()
    sender = config["email_sender"]["address"]
    password = config["email_sender"]["password"]
    smtp_server = config.get("email_sender", "smtp_server", fallback=DEFAULT_SMTP_SERVER)

    # https://docs.python.org/3/library/email-examples.html
    msg = MIMEMultipart("alternative")
    msg["From"] = sender
    msg["To"] = ", ".join(recipients)
    msg["Subject"] = subject
    msg.attach(MIMEText(text, "plain"))
    if html is not None:
        msg.attach(MIMEText(html, "html"))

    # http://stackoverflow.com/a/17596848/2900840
    # `step` tracks how far we got, so an error can say where it happened.
    step = f"connecting to {smtp_server}"
    try:
        with smtplib.SMTP(smtp_server) as s:
            step = "starting TLS"
            s.ehlo()
            s.starttls()
            step = f"logging in as {sender}"
            s.login(sender, password)
            step = "sending the message"
            s.sendmail(sender, recipients, msg.as_string())
            # Leaving the `with` block sends QUIT, which raises if the server's reply is unexpected
            step = "closing the connection (the message was already sent)"
    except (smtplib.SMTPException, OSError) as e:
        message = f"E-mail failed while {step}: {type(e).__name__}: {e}"
        if step.startswith("logging in"):
            message += f" ({LOGIN_FAILURE_HINT})"
        raise MailerError(message) from e


def get_curator_emails() -> list[str]:
    """Addresses in gear.ini [curation] notify_emails."""
    config = ServerConfig().parse()
    value = config.get("curation", "notify_emails", fallback="")
    return [address.strip() for address in value.split(",") if address.strip()]


def notify_curators(subject: str, text: str) -> bool:
    """
    E-mail the gEAR curators. Returns False, after logging why, if no curators are configured
    or delivery fails, so callers can carry on.
    """
    recipients = get_curator_emails()
    if not recipients:
        print(f"No [curation] notify_emails configured; not sending: {subject}", file=sys.stderr)
        return False

    try:
        send_email(recipients, subject, text)
    except Exception as e:
        print(f"Could not e-mail curators ({subject}): {e}", file=sys.stderr)
        return False
    return True
