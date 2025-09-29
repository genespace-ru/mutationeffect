package ru.biosoft.mutationeffect;

public class VariantAttribute<T> {
	public String name;
	
	//T is one of: Number, String, JsonValue, JSONSerializable
	public T value;
	
	public VariantAttribute(String name, T value)
	{
		this.name = name;
		this.value = value;
	}
	
	public String error;

}
