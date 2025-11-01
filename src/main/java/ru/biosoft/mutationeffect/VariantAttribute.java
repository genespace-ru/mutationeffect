package ru.biosoft.mutationeffect;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

public class VariantAttribute<T> {
	public String name;
	
	//T is one of: Boolean, Integer, Long, Double, String, JsonValue, JSONSerializable
	private T value;
	public Exception error;
	
	public VariantAttribute(String name, T value)
	{
		this.name = name;
		this.value = value;
	}
	
	public T getValue()
	{
		if(error != null)
			throw new MissingVariantAttributeException(name);
		return value;
	}

	
	public JsonObject toJson()
	{
		
		JsonObjectBuilder builder = Json.createObjectBuilder();
		builder.add("name", name);
		if(error != null)
		{
			ByteArrayOutputStream bos = new ByteArrayOutputStream();
			error.printStackTrace(new PrintStream(bos, true));
			String st = new String(bos.toByteArray(), StandardCharsets.UTF_8);
			
			builder.add( "error", Json.createObjectBuilder()
				.add("message", error.getMessage())
				.add("stack_trace", st) );
		}
		else
		{
			JsonValue jsonValue;
			if(value instanceof Boolean)
				jsonValue = ((Boolean)value)?JsonValue.TRUE:JsonValue.FALSE;
			else if(value instanceof Integer)
				jsonValue = Json.createValue(((Integer)value).intValue());
			else if(value instanceof Long)
				jsonValue = Json.createValue(((Long)value).longValue());
			else if(value instanceof Double)
				jsonValue = Json.createValue(((Double)value).doubleValue());
			else if(value instanceof String)
				jsonValue = Json.createValue((String)value);
			else if(value instanceof JsonValue)
				jsonValue = (JsonValue)value;
			else if (value instanceof JSONSerializable)
				jsonValue = ((JSONSerializable)value).toJSON();
			else if(value == null)
				throw new NullPointerException();
			else
				throw new IllegalArgumentException("Unsupported value type: " + value.getClass());
			builder.add("value", jsonValue);
		}
		return builder.build();
	}

}
