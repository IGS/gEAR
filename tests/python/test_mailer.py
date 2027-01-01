"""
gear.mailer.send_email: SMTP failures must say which step failed.

Gmail closes the connection without a reply when it refuses a login (for example, a revoked app
password). smtplib reports that only as "Connection unexpectedly closed", which on its own does not
point at the credentials. send_email wraps SMTP failures in MailerError naming the step.
"""

import configparser
import smtplib

import pytest
from gear import mailer

SMTP_SERVER = "smtp.example.org:587"


class FakeSMTP:
    """Stands in for smtplib.SMTP. fail_at names the method that raises, if any."""

    fail_at = None
    error = None
    instances = []

    def __init__(self, host):
        self.host = host
        self.calls = []
        FakeSMTP.instances.append(self)
        self._maybe_fail("connect")

    def _maybe_fail(self, step):
        self.calls.append(step)
        if FakeSMTP.fail_at == step:
            raise FakeSMTP.error

    def __enter__(self):
        return self

    def __exit__(self, *exc_info):
        self.calls.append("quit")

    def ehlo(self):
        self._maybe_fail("ehlo")

    def starttls(self):
        self._maybe_fail("starttls")

    def login(self, user, password):
        self._maybe_fail("login")

    def sendmail(self, sender, recipients, message):
        self._maybe_fail("sendmail")


@pytest.fixture
def fake_smtp(monkeypatch):
    config = configparser.ConfigParser()
    config.read_dict({"email_sender": {
        "address": "sender@example.org", "password": "secret", "smtp_server": SMTP_SERVER,
    }})
    monkeypatch.setattr(mailer.ServerConfig, "parse", lambda self: config)
    monkeypatch.setattr(mailer.smtplib, "SMTP", FakeSMTP)
    FakeSMTP.fail_at = None
    FakeSMTP.error = None
    FakeSMTP.instances = []
    return FakeSMTP


def test_successful_send_runs_every_step_and_quits(fake_smtp):
    mailer.send_email(["user@example.org"], "Subject", "Body")

    (smtp,) = fake_smtp.instances
    assert smtp.host == SMTP_SERVER
    assert smtp.calls == ["connect", "ehlo", "starttls", "login", "sendmail", "quit"]


def test_login_disconnect_names_the_login_step_and_the_app_password(fake_smtp):
    fake_smtp.fail_at = "login"
    fake_smtp.error = smtplib.SMTPServerDisconnected("Connection unexpectedly closed")

    with pytest.raises(mailer.MailerError) as raised:
        mailer.send_email(["user@example.org"], "Subject", "Body")

    message = str(raised.value)
    assert "logging in as sender@example.org" in message
    assert "Connection unexpectedly closed" in message
    assert "app password" in message
    assert "secret" not in message
    assert isinstance(raised.value.__cause__, smtplib.SMTPServerDisconnected)


def test_connection_failure_names_the_server(fake_smtp):
    fake_smtp.fail_at = "connect"
    fake_smtp.error = ConnectionRefusedError("Connection refused")

    with pytest.raises(mailer.MailerError) as raised:
        mailer.send_email(["user@example.org"], "Subject", "Body")

    message = str(raised.value)
    assert f"connecting to {SMTP_SERVER}" in message
    assert "app password" not in message


@pytest.mark.parametrize("step, expected", [
    ("starttls", "starting TLS"),
    ("sendmail", "sending the message"),
])
def test_other_failures_name_their_step(fake_smtp, step, expected):
    fake_smtp.fail_at = step
    fake_smtp.error = smtplib.SMTPServerDisconnected("Connection unexpectedly closed")

    with pytest.raises(mailer.MailerError, match=expected):
        mailer.send_email(["user@example.org"], "Subject", "Body")
