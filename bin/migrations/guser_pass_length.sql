-- Widens guser.pass so it can hold a salted scrypt hash (see lib/gear/passwords.py).
-- Brings an existing gear_portal database in line with create_schema.sql. Run it before deploying
--  the code that writes scrypt hashes. Existing passwords keep working, and running it again is harmless.
--
-- Usage: mysql -u <user> -p gear_portal < bin/migrations/guser_pass_length.sql

ALTER TABLE guser MODIFY pass VARCHAR(255);
